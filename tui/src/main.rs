//! psp-watch: a terminal view of a memetic protein-structure search in progress.
//!
//! The search writes events.jsonl and knows nothing about this program; this program reads that
//! file and never writes to it. Nothing here can slow or break a run, which matters when a run is
//! hours long - and it means the viewer can be started, stopped and restarted freely, including
//! against a finished run's file to replay what happened.
//!
//!     psp-watch results/1L2Y-seed7-1797/events.jsonl
//!     psp-watch results/1L2Y-seed7-1797    # a directory: its events.jsonl
//!     psp-watch                            # the newest events.jsonl under ./results

mod app;
mod events;
mod structure;
mod ui;

use anyhow::{Context, Result};
use crossterm::event::{self, Event as TermEvent, KeyCode, KeyEventKind};
use crossterm::terminal::{disable_raw_mode, enable_raw_mode, EnterAlternateScreen, LeaveAlternateScreen};
use crossterm::ExecutableCommand;
use ratatui::prelude::*;
use std::io::stdout;
use std::path::{Path, PathBuf};
use std::time::Duration;

use app::App;
use events::Tail;

const POLL: Duration = Duration::from_millis(100);

fn main() -> Result<()> {
    let path = match std::env::args().nth(1) {
        Some(argument) => resolve(Path::new(&argument))?,
        // `memetic-psp run` writes to ./results by default, one directory per run.
        None => newest(Path::new("results")).context(
            "no events.jsonl found under ./results - pass one explicitly: psp-watch <path>",
        )?,
    };

    // The terminal is restored even on a panic, so a crash does not leave an unusable shell.
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let _ = restore();
        hook(info);
    }));

    enable_raw_mode()?;
    stdout().execute(EnterAlternateScreen)?;
    let mut terminal = Terminal::new(CrosstermBackend::new(stdout()))?;
    let result = run(&mut terminal, Tail::new(path));
    restore()?;
    result
}

fn restore() -> Result<()> {
    disable_raw_mode()?;
    stdout().execute(LeaveAlternateScreen)?;
    Ok(())
}

fn run(terminal: &mut Terminal<impl Backend>, mut tail: Tail) -> Result<()> {
    let mut app = App::default();
    loop {
        if !app.paused {
            for event in tail.poll()? {
                app.apply(event);
            }
        }
        app.view.step();
        terminal.draw(|frame| ui::draw(frame, &app))?;

        if event::poll(POLL)? {
            if let TermEvent::Key(key) = event::read()? {
                if key.kind == KeyEventKind::Press {
                    match key.code {
                        KeyCode::Char('q') | KeyCode::Esc => app.should_quit = true,
                        KeyCode::Char('p') => app.paused = !app.paused,
                        KeyCode::Left | KeyCode::Char('h') => app.view.turn(-0.15, 0.0),
                        KeyCode::Right | KeyCode::Char('l') => app.view.turn(0.15, 0.0),
                        KeyCode::Down | KeyCode::Char('j') => app.view.turn(0.0, -0.15),
                        KeyCode::Up | KeyCode::Char('k') => app.view.turn(0.0, 0.15),
                        KeyCode::Char('r') => app.view.spinning = !app.view.spinning,
                        _ => {}
                    }
                }
            }
        }
        if app.should_quit {
            return Ok(());
        }
    }
}

/// A file is taken as given; a directory means the events.jsonl inside it.
fn resolve(path: &Path) -> Result<PathBuf> {
    if path.is_dir() {
        let inside = path.join("events.jsonl");
        if inside.exists() {
            return Ok(inside);
        }
        // A run directory holds one directory per run, so fall back to the newest of those.
        return newest(path).with_context(|| format!("no events.jsonl under {}", path.display()));
    }
    Ok(path.to_path_buf())
}

/// The most recently modified events.jsonl at most two levels below `root`, which is where a run
/// writes it: results/<target>-seed<n>-<stamp>/events.jsonl.
fn newest(root: &Path) -> Option<PathBuf> {
    let mut candidates = Vec::new();
    let mut directories = vec![root.to_path_buf()];
    for _ in 0..3 {
        let mut next = Vec::new();
        for directory in directories.drain(..) {
            let Ok(entries) = std::fs::read_dir(&directory) else {
                continue;
            };
            for entry in entries.flatten() {
                let path = entry.path();
                if path.is_dir() {
                    next.push(path);
                } else if path.file_name().is_some_and(|name| name == "events.jsonl") {
                    if let Ok(modified) = entry.metadata().and_then(|meta| meta.modified()) {
                        candidates.push((modified, path));
                    }
                }
            }
        }
        directories = next;
    }
    candidates.sort_by_key(|(modified, _)| *modified);
    candidates.pop().map(|(_, path)| path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plain_path_is_used_as_given() {
        let path = PathBuf::from("/tmp/some/events.jsonl");
        assert_eq!(resolve(&path).unwrap(), path);
    }

    #[test]
    fn a_directory_resolves_to_the_events_file_inside_it() {
        let dir = std::env::temp_dir().join(format!("psp-resolve-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("events.jsonl"), b"").unwrap();
        assert_eq!(resolve(&dir).unwrap(), dir.join("events.jsonl"));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_newest_run_is_found_below_a_runs_directory() {
        let root = std::env::temp_dir().join(format!("psp-newest-{}", std::process::id()));
        let older = root.join("a-run");
        let newer = root.join("b-run");
        std::fs::create_dir_all(&older).unwrap();
        std::fs::create_dir_all(&newer).unwrap();
        std::fs::write(older.join("events.jsonl"), b"").unwrap();
        std::thread::sleep(Duration::from_millis(20));
        std::fs::write(newer.join("events.jsonl"), b"").unwrap();

        assert_eq!(newest(&root).unwrap(), newer.join("events.jsonl"));
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn an_empty_tree_yields_nothing_rather_than_an_error() {
        assert!(newest(Path::new("/nonexistent-root")).is_none());
    }
}
