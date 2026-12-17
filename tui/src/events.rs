//! Reading the run's event stream.
//!
//! The Python side writes one JSON object per line and flushes as it goes, so this follows the
//! file the way `tail -f` does: read whatever complete lines exist, remember the offset, come
//! back later. Two details matter and both come from the writer being a live process.
//!
//! A final line may be half-written when we reach it. Rather than parse a truncated object, we
//! only consume up to the last newline and leave the remainder for the next pass.
//!
//! Unknown events and unknown fields are ignored rather than refused, so that adding either on
//! the Python side does not break a viewer someone is already running.

use anyhow::Result;
use serde::Deserialize;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Deserialize)]
pub struct Agent {
    pub id: usize,
    pub current: Option<f64>,
    pub best: Option<f64>,
    #[serde(default)]
    pub pockets: usize,
    #[serde(default)]
    pub restarts: usize,
    #[serde(default)]
    pub leader: Option<usize>,
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct RunHeader {
    #[serde(default)]
    pub target: String,
    #[serde(default)]
    pub sequence: String,
    #[serde(default)]
    pub secondary: String,
    #[serde(default)]
    pub residues: usize,
    #[serde(default)]
    pub agents: usize,
    #[serde(default)]
    pub seed: u64,
    #[serde(default)]
    pub units: String,
    #[serde(default)]
    pub refinement: String,
    #[serde(default)]
    pub workers: usize,
    #[serde(default)]
    pub max_generations: Option<u64>,
    #[serde(default)]
    pub max_seconds: Option<f64>,
    #[serde(default)]
    pub max_evaluations: Option<u64>,
    /// The experimental structure's alpha carbons, in angstroms.
    #[serde(default)]
    pub native_trace: Option<Vec<[f64; 3]>>,
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct Generation {
    pub generation: u64,
    pub best_energy: Option<f64>,
    pub mean_pocket_energy: Option<f64>,
    pub jump_radius: Option<f64>,
    #[serde(default)]
    pub evaluations: u64,
    #[serde(default)]
    pub elapsed: f64,
    #[serde(default)]
    pub restarts: u64,
    #[serde(default)]
    pub pockets_stored: u64,
    #[serde(default)]
    pub pockets_swapped: u64,
    #[serde(default)]
    pub agents: Vec<Agent>,
    /// The best structure so far, superposed onto the native by the writer.
    #[serde(default)]
    pub trace: Option<Vec<[f64; 3]>>,
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct Finish {
    pub best_energy: Option<f64>,
    pub best_relaxed_energy: Option<f64>,
    #[serde(default)]
    pub generations: u64,
    #[serde(default)]
    pub evaluations: u64,
    #[serde(default)]
    pub seconds: f64,
    pub rmsd_ca: Option<f64>,
}

#[derive(Debug, Clone)]
pub enum Event {
    Run(Box<RunHeader>),
    Generation(Box<Generation>),
    Finish(Box<Finish>),
}

/// Follows a JSON Lines file that another process is still appending to.
pub struct Tail {
    path: PathBuf,
    offset: u64,
    remainder: String,
}

impl Tail {
    pub fn new(path: impl AsRef<Path>) -> Self {
        Self {
            path: path.as_ref().to_path_buf(),
            offset: 0,
            remainder: String::new(),
        }
    }

    /// Every complete event appended since the last call. Absent file yields nothing, because a
    /// viewer may well be started before the run it is waiting for.
    pub fn poll(&mut self) -> Result<Vec<Event>> {
        let Ok(mut file) = File::open(&self.path) else {
            return Ok(Vec::new());
        };
        let length = file.metadata()?.len();
        if length < self.offset {
            // The file was replaced by a new run: start again rather than read from the middle.
            self.offset = 0;
            self.remainder.clear();
        }
        if length == self.offset {
            return Ok(Vec::new());
        }
        file.seek(SeekFrom::Start(self.offset))?;
        let mut text = String::new();
        BufReader::new(&file).read_to_string(&mut text)?;
        self.offset = length;

        self.remainder.push_str(&text);
        let consumed = match self.remainder.rfind('\n') {
            Some(index) => index + 1,
            None => return Ok(Vec::new()), // nothing complete yet
        };
        let complete: String = self.remainder.drain(..consumed).collect();

        let mut events = Vec::new();
        for line in complete.lines().filter(|line| !line.trim().is_empty()) {
            if let Some(event) = parse(line) {
                events.push(event);
            }
        }
        Ok(events)
    }
}

fn parse(line: &str) -> Option<Event> {
    let value: serde_json::Value = serde_json::from_str(line).ok()?;
    match value.get("event")?.as_str()? {
        "run" => serde_json::from_value(value)
            .ok()
            .map(|header| Event::Run(Box::new(header))),
        "generation" => serde_json::from_value(value)
            .ok()
            .map(|generation| Event::Generation(Box::new(generation))),
        "finish" => serde_json::from_value(value)
            .ok()
            .map(|finish| Event::Finish(Box::new(finish))),
        _ => None, // an event this viewer predates
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn write(path: &Path, text: &str) {
        let mut file = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
            .unwrap();
        file.write_all(text.as_bytes()).unwrap();
    }

    #[test]
    fn a_missing_file_is_not_an_error() {
        let mut tail = Tail::new("/nonexistent/events.jsonl");
        assert!(tail.poll().unwrap().is_empty());
    }

    #[test]
    fn a_half_written_line_waits_for_its_newline() {
        let dir = std::env::temp_dir().join(format!("psp-watch-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("partial.jsonl");
        let _ = std::fs::remove_file(&path);

        write(&path, "{\"event\":\"generation\",\"generation\":1}\n{\"event\":\"gener");
        let mut tail = Tail::new(&path);
        let events = tail.poll().unwrap();
        assert_eq!(events.len(), 1, "the truncated second line must not be parsed");

        // Once the rest arrives, the line parses - and is not counted twice.
        write(&path, "ation\",\"generation\":2}\n");
        let events = tail.poll().unwrap();
        assert_eq!(events.len(), 1);
        match &events[0] {
            Event::Generation(generation) => assert_eq!(generation.generation, 2),
            other => panic!("expected a generation, got {other:?}"),
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn unknown_events_and_fields_are_ignored() {
        assert!(parse("{\"event\":\"something-new\",\"x\":1}").is_none());
        let event = parse("{\"event\":\"generation\",\"generation\":3,\"invented\":true}");
        assert!(matches!(event, Some(Event::Generation(_))));
    }
}
