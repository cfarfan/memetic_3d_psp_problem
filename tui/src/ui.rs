//! Drawing. Energies span many orders of magnitude early in a run, so the chart plots log10 of
//! the distance above the best seen, not the raw number: a linear axis spends all its height on
//! one early clash and shows nothing of the rest.

use ratatui::prelude::*;
use ratatui::widgets::{Block, Borders, Cell, Gauge, Paragraph, Row, Sparkline, Table, Wrap};

use crate::app::App;

const ACCENT: Color = Color::Cyan;
const MUTED: Color = Color::DarkGray;

pub fn draw(frame: &mut Frame, app: &App) {
    let area = frame.area();
    let rows = Layout::vertical([
        Constraint::Length(5), // header: two borders, a summary line, sequence, structure
        Constraint::Length(3), // progress
        Constraint::Min(8),    // chart + agents
        Constraint::Length(3), // footer
    ])
    .split(area);

    header(frame, rows[0], app);
    progress(frame, rows[1], app);

    let middle = Layout::horizontal([Constraint::Percentage(55), Constraint::Percentage(45)])
        .split(rows[2]);
    chart(frame, middle[0], app);
    agents(frame, middle[1], app);
    footer(frame, rows[3], app);
}

fn header(frame: &mut Frame, area: Rect, app: &App) {
    let text = match &app.header {
        None => vec![Line::from(Span::styled(
            "waiting for a run to start...",
            Style::default().fg(MUTED),
        ))],
        Some(header) => vec![
            Line::from(vec![
                Span::styled(
                    header.target.clone(),
                    Style::default().fg(ACCENT).add_modifier(Modifier::BOLD),
                ),
                Span::raw(format!(
                    "  {} residues  {} agents  seed {}  {} refinement  {} worker{}",
                    header.residues,
                    header.agents,
                    header.seed,
                    header.refinement,
                    header.workers,
                    if header.workers == 1 { "" } else { "s" }
                )),
            ]),
            Line::from(Span::styled(header.sequence.clone(), Style::default().fg(Color::White))),
            Line::from(Span::styled(header.secondary.clone(), Style::default().fg(MUTED))),
        ],
    };
    frame.render_widget(
        Paragraph::new(text)
            .block(Block::default().borders(Borders::ALL).title(" target "))
            .wrap(Wrap { trim: true }),
        area,
    );
}

fn progress(frame: &mut Frame, area: Rect, app: &App) {
    let label = match (&app.latest, app.rate()) {
        (Some(latest), Some(rate)) => format!(
            "gen {}  {:.0} evals/s  {:.0}s elapsed",
            latest.generation, rate, latest.elapsed
        ),
        _ => "no generations yet".to_string(),
    };
    // Without a budget there is nothing honest to fill a bar with, so it stays empty.
    let ratio = app.progress().unwrap_or(0.0);
    frame.render_widget(
        Gauge::default()
            .block(Block::default().borders(Borders::ALL).title(" progress "))
            .gauge_style(Style::default().fg(ACCENT))
            .ratio(ratio)
            .label(label),
        area,
    );
}

/// log10 of each energy's distance above the lowest seen, so a chart that starts at 1e13 and ends
/// at 1e2 still shows the shape of the descent. The lowest point is given the floor of the scale.
pub fn scaled(series: &[f64]) -> Vec<u64> {
    let Some(&lowest) = series.iter().min_by(|a, b| a.total_cmp(b)) else {
        return Vec::new();
    };
    series
        .iter()
        .map(|value| {
            let above = (value - lowest).max(0.0);
            // +1 keeps log10 defined and non-negative at the minimum itself.
            ((above + 1.0).log10() * 100.0).round() as u64
        })
        .collect()
}

fn chart(frame: &mut Frame, area: Rect, app: &App) {
    let units = app
        .header
        .as_ref()
        .map(|header| header.units.as_str())
        .unwrap_or("");
    let title = match app.improvement() {
        Some((first, last)) => format!(
            " best energy ({units})  {} -> {} ",
            number(Some(first)),
            number(Some(last))
        ),
        None => format!(" best energy ({units}) "),
    };
    let block = Block::default().borders(Borders::ALL).title(title);
    if app.best_energy.is_empty() {
        frame.render_widget(
            Paragraph::new(Span::styled(
                "nothing plotted yet",
                Style::default().fg(MUTED),
            ))
            .block(block),
            area,
        );
        return;
    }
    // Only as many points as there are columns, most recent last.
    let width = area.width.saturating_sub(2) as usize;
    let start = app.best_energy.len().saturating_sub(width.max(1));
    let data = scaled(&app.best_energy[start..]);
    frame.render_widget(
        Sparkline::default()
            .block(block)
            .data(&data)
            .style(Style::default().fg(ACCENT)),
        area,
    );
}

fn agents(frame: &mut Frame, area: Rect, app: &App) {
    let block = Block::default()
        .borders(Borders::ALL)
        .title(format!(" {} agents ", app.agents.len()));
    if app.agents.is_empty() {
        frame.render_widget(
            Paragraph::new(Span::styled("no agents yet", Style::default().fg(MUTED))).block(block),
            area,
        );
        return;
    }
    let best_overall = app
        .agents
        .iter()
        .filter_map(|agent| agent.best)
        .min_by(|a, b| a.total_cmp(b));

    let rows: Vec<Row> = app
        .agents
        .iter()
        .map(|agent| {
            let is_best = matches!((agent.best, best_overall), (Some(a), Some(b)) if a <= b);
            let style = if is_best {
                Style::default().fg(ACCENT).add_modifier(Modifier::BOLD)
            } else {
                Style::default()
            };
            // A leader is an agent with supporters; the thesis arranges them in a ternary tree.
            let role = match agent.leader {
                None => "root".to_string(),
                Some(leader) => format!("<- {leader}"),
            };
            Row::new(vec![
                Cell::from(agent.id.to_string()),
                Cell::from(role),
                Cell::from(number(agent.current)),
                Cell::from(number(agent.best)),
                Cell::from(agent.pockets.to_string()),
                Cell::from(agent.restarts.to_string()),
            ])
            .style(style)
        })
        .collect();

    frame.render_widget(
        Table::new(
            rows,
            [
                Constraint::Length(3),
                Constraint::Length(7),
                Constraint::Min(10),
                Constraint::Min(10),
                Constraint::Length(4),
                Constraint::Length(4),
            ],
        )
        .header(
            Row::new(vec!["id", "leader", "current", "best", "pkt", "rst"])
                .style(Style::default().fg(MUTED)),
        )
        .block(block),
        area,
    );
}

fn number(value: Option<f64>) -> String {
    match value {
        None => "-".to_string(),
        // Energies range over many orders of magnitude; exponent form keeps the column aligned.
        Some(value) if value.abs() >= 100_000.0 => format!("{value:.2e}"),
        Some(value) => format!("{value:.2}"),
    }
}

fn footer(frame: &mut Frame, area: Rect, app: &App) {
    let line = if let Some(finish) = &app.finish {
        let rmsd = match finish.rmsd_ca {
            Some(value) => format!("  CA-RMSD {value:.2} A"),
            None => String::new(),
        };
        Line::from(Span::styled(
            format!(
                "finished: best {:.2}{}  {} generations  {} evaluations  {:.1}s{}",
                finish.best_energy.unwrap_or(f64::NAN),
                match finish.best_relaxed_energy {
                    Some(relaxed) => format!(" (relaxed {relaxed:.2})"),
                    None => String::new(),
                },
                finish.generations,
                finish.evaluations,
                finish.seconds,
                rmsd
            ),
            Style::default().fg(Color::Green),
        ))
    } else if app.running() {
        let radius = app
            .latest
            .as_ref()
            .and_then(|latest| latest.jump_radius)
            .unwrap_or(f64::NAN);
        let latest = app.latest.as_ref();
        let mean = latest
            .and_then(|l| l.mean_pocket_energy)
            .map(|value| format!("{value:.1}"))
            .unwrap_or_else(|| "-".into());
        let churn = latest
            .map(|l| format!("{} stored / {} swapped", l.pockets_stored, l.pockets_swapped))
            .unwrap_or_else(|| "-".into());
        Line::from(vec![
            Span::styled(
                if app.paused { "paused " } else { "running" },
                Style::default().fg(if app.paused { Color::Yellow } else { ACCENT }),
            ),
            Span::raw(format!(
                "  radius {radius:.2}  pockets mean {mean}  {churn}  restarts {}  q quit  p pause",
                latest.map(|l| l.restarts).unwrap_or(0)
            )),
        ])
    } else {
        Line::from(Span::styled(
            "watching for events...   q quit",
            Style::default().fg(MUTED),
        ))
    };
    frame.render_widget(
        Paragraph::new(line).block(Block::default().borders(Borders::ALL)),
        area,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_chart_scale_survives_thirteen_orders_of_magnitude() {
        // A real run starts with a steric clash and ends in the hundreds. On a linear axis every
        // point but the first would be flat against the floor.
        let series = vec![1.0e13, 1.0e6, 900.0, 650.0, 600.0];
        let scaled = scaled(&series);
        assert_eq!(scaled.last(), Some(&0), "the lowest point sits on the floor");
        assert!(scaled[0] > scaled[1], "the descent must be visible");
        assert!(scaled[2] > scaled[3] && scaled[3] > scaled[4], "and so must its tail");
    }

    #[test]
    fn an_empty_series_scales_to_nothing_rather_than_panicking() {
        assert!(scaled(&[]).is_empty());
    }

    #[test]
    fn a_flat_series_is_all_floor() {
        assert_eq!(scaled(&[5.0, 5.0, 5.0]), vec![0, 0, 0]);
    }

    #[test]
    fn large_energies_are_shown_in_exponent_form() {
        assert_eq!(number(None), "-");
        assert_eq!(number(Some(-586.31)), "-586.31");
        assert!(number(Some(3.4e12)).contains('e'));
    }
}

#[cfg(test)]
mod render_tests {
    use super::*;
    use crate::events::{Agent, Event, Generation, RunHeader};
    use ratatui::backend::TestBackend;

    /// Render a plausible mid-run frame and return it as text, so the layout can be looked at
    /// rather than reasoned about. A chart that overflows its box is invisible in unit tests.
    pub fn frame_text(width: u16, height: u16) -> String {
        let mut app = App::default();
        app.apply(Event::Run(Box::new(RunHeader {
            target: "1L2Y".into(),
            sequence: "NLYIQWLKDGGPSSGRPPPS".into(),
            secondary: "CCHHHHHHHHCCCCCCCCCC".into(),
            residues: 20,
            agents: 13,
            seed: 7,
            units: "kcal/mol".into(),
            refinement: "gradient".into(),
            workers: 3,
            max_generations: Some(200),
            ..RunHeader::default()
        })));
        for (number, energy) in [(1u64, 3.4e12), (2, 8.1e5), (3, 9100.0), (4, 1850.0), (5, 912.4)] {
            app.apply(Event::Generation(Box::new(Generation {
                generation: number,
                best_energy: Some(energy),
                mean_pocket_energy: Some(energy * 1.4),
                jump_radius: Some(90.0 * 0.92_f64.powi(number as i32)),
                evaluations: number * 2100,
                elapsed: number as f64 * 6.0,
                restarts: 1,
                pockets_stored: 4,
                pockets_swapped: 2,
                agents: (0..13)
                    .map(|id| Agent {
                        id,
                        current: Some(energy * (1.0 + id as f64 / 20.0)),
                        best: Some(energy * (1.0 + id as f64 / 40.0)),
                        pockets: 3,
                        restarts: 0,
                        leader: if id == 0 { None } else { Some((id - 1) / 3) },
                    })
                    .collect(),
            })));
        }
        let mut terminal = Terminal::new(TestBackend::new(width, height)).unwrap();
        terminal.draw(|frame| draw(frame, &app)).unwrap();
        let buffer = terminal.backend().buffer().clone();
        (0..buffer.area.height)
            .map(|y| {
                (0..buffer.area.width)
                    .map(|x| buffer[(x, y)].symbol().to_string())
                    .collect::<String>()
                    .trim_end()
                    .to_string()
            })
            .collect::<Vec<_>>()
            .join("\n")
    }

    #[test]
    fn show_frame() {
        // Printed by `cargo test -- --nocapture show_frame` so the layout can be inspected.
        println!("{}", frame_text(100, 24));
    }

    #[test]
    fn the_frame_fits_a_small_terminal_without_panicking() {
        for (width, height) in [(80, 24), (100, 30), (40, 14), (200, 60)] {
            let text = frame_text(width, height);
            assert!(text.lines().count() <= height as usize);
            assert!(
                text.lines().all(|line| line.chars().count() <= width as usize),
                "a line overflowed {width} columns"
            );
        }
    }

    #[test]
    fn the_frame_names_the_target_its_units_and_its_agents() {
        let text = frame_text(100, 24);
        assert!(text.contains("1L2Y"), "the target must be identifiable");
        assert!(text.contains("kcal/mol"), "units must never be left to guesswork");
        assert!(text.contains("13 agents"));
        assert!(text.contains("gen 5"));
    }
}
