//! What the viewer knows, kept separately from how it is drawn so it can be tested headless.

use crate::events::{Agent, Event, Finish, Generation, RunHeader};
use crate::structure::View;

/// The most recent generations are kept for the sparkline; the rest is summary state.
const HISTORY: usize = 2048;

#[derive(Default)]
pub struct App {
    pub header: Option<RunHeader>,
    pub finish: Option<Finish>,
    pub latest: Option<Generation>,
    pub best_energy: Vec<f64>,
    pub agents: Vec<Agent>,
    pub seen: u64,
    pub paused: bool,
    pub should_quit: bool,
    pub native_trace: Vec<[f64; 3]>,
    pub candidate_trace: Vec<[f64; 3]>,
    pub view: View,
}

impl App {
    pub fn apply(&mut self, event: Event) {
        match event {
            Event::Run(header) => {
                // A new header means a new run wrote over the file: forget the previous one
                // rather than draw a chart that splices two searches together.
                // The viewing angle belongs to the person watching, not to the run, so a new
                // run is shown from wherever they had turned the last one.
                let native = header.native_trace.clone().unwrap_or_default();
                *self = App {
                    header: Some(*header),
                    paused: self.paused,
                    view: self.view,
                    native_trace: native,
                    ..App::default()
                };
            }
            Event::Generation(generation) => {
                self.seen += 1;
                if let Some(energy) = generation.best_energy {
                    if energy.is_finite() {
                        self.best_energy.push(energy);
                        if self.best_energy.len() > HISTORY {
                            self.best_energy.remove(0);
                        }
                    }
                }
                if let Some(trace) = &generation.trace {
                    self.candidate_trace = trace.clone();
                }
                self.agents = generation.agents.clone();
                self.latest = Some(*generation);
            }
            Event::Finish(finish) => self.finish = Some(*finish),
        }
    }

    pub fn running(&self) -> bool {
        self.header.is_some() && self.finish.is_none()
    }

    /// How far through the budget we are, when the budget makes that knowable.
    pub fn progress(&self) -> Option<f64> {
        let header = self.header.as_ref()?;
        let latest = self.latest.as_ref()?;
        let fraction = if let Some(limit) = header.max_generations {
            latest.generation as f64 / limit as f64
        } else if let Some(limit) = header.max_evaluations {
            latest.evaluations as f64 / limit as f64
        } else if let Some(limit) = header.max_seconds {
            latest.elapsed / limit
        } else {
            return None;
        };
        Some(fraction.clamp(0.0, 1.0))
    }

    /// Evaluations per second over the run so far, which is the number worth watching when the
    /// point of the exercise is making the search faster.
    pub fn rate(&self) -> Option<f64> {
        let latest = self.latest.as_ref()?;
        (latest.elapsed > 0.0).then(|| latest.evaluations as f64 / latest.elapsed)
    }

    /// Improvement over the run, as a share of the first recorded energy's distance travelled.
    pub fn improvement(&self) -> Option<(f64, f64)> {
        let first = *self.best_energy.first()?;
        let last = *self.best_energy.last()?;
        Some((first, last))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn generation(number: u64, energy: f64) -> Event {
        Event::Generation(Box::new(Generation {
            generation: number,
            best_energy: Some(energy),
            evaluations: number * 100,
            elapsed: number as f64,
            ..Generation::default()
        }))
    }

    #[test]
    fn a_second_run_header_clears_the_first_run_s_history() {
        let mut app = App::default();
        app.apply(Event::Run(Box::new(RunHeader {
            target: "1L2Y".into(),
            ..RunHeader::default()
        })));
        app.apply(generation(1, 900.0));
        app.apply(generation(2, 800.0));
        assert_eq!(app.best_energy.len(), 2);

        app.apply(Event::Run(Box::new(RunHeader {
            target: "1E0Q".into(),
            ..RunHeader::default()
        })));
        assert!(app.best_energy.is_empty(), "a new run must not inherit a chart");
        assert_eq!(app.header.unwrap().target, "1E0Q");
    }

    #[test]
    fn infinite_energies_stay_out_of_the_chart() {
        // The first generations can report an infinite best before anything is stored.
        let mut app = App::default();
        app.apply(Event::Generation(Box::new(Generation {
            generation: 1,
            best_energy: None,
            ..Generation::default()
        })));
        app.apply(generation(2, 500.0));
        assert_eq!(app.best_energy, vec![500.0]);
        assert_eq!(app.seen, 2, "the generation still counts, only its energy is unusable");
    }

    #[test]
    fn progress_follows_whichever_budget_the_run_was_given() {
        let mut app = App::default();
        app.apply(Event::Run(Box::new(RunHeader {
            max_generations: Some(10),
            ..RunHeader::default()
        })));
        app.apply(generation(5, 1.0));
        assert_eq!(app.progress(), Some(0.5));

        let mut app = App::default();
        app.apply(Event::Run(Box::new(RunHeader {
            max_evaluations: Some(1000),
            ..RunHeader::default()
        })));
        app.apply(generation(2, 1.0)); // 200 evaluations
        assert_eq!(app.progress(), Some(0.2));

        // No budget in the header means no honest progress bar.
        let mut app = App::default();
        app.apply(Event::Run(Box::new(RunHeader::default())));
        app.apply(generation(2, 1.0));
        assert_eq!(app.progress(), None);
    }

    #[test]
    fn a_run_is_running_until_it_finishes() {
        let mut app = App::default();
        assert!(!app.running(), "nothing has started yet");
        app.apply(Event::Run(Box::new(RunHeader::default())));
        assert!(app.running());
        app.apply(Event::Finish(Box::new(Finish::default())));
        assert!(!app.running());
    }

    #[test]
    fn the_rate_is_evaluations_over_elapsed_time() {
        let mut app = App::default();
        app.apply(generation(4, 1.0)); // 400 evaluations in 4 seconds
        assert_eq!(app.rate(), Some(100.0));
    }
}
