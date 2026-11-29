//! The saved form of one sweep.
//!
//! A results file is a CSV. Before the column names come `# key: value` lines
//! that say which commit and which machine produced the numbers, because timings
//! from different machines or builds are not comparable.

use std::{fs, path::Path, process::Command};

/// Where `compare` and the analyze command look for the baseline by default.
pub const DEFAULT_BASELINE: &str = "results/baseline.csv";

const HEADER: &str = "method,param,n,time_ms,time_min_ms,time_max_ms,rms_error,max_error";

/// One configuration: a method, its parameter, and N.
///
/// The time is the median over the repeats, with the fastest and slowest run
/// kept so a reader can tell a real change from noise.
#[derive(Clone, Debug)]
pub struct Row {
    /// `direct`, `bh` or `fmm`.
    pub method: String,
    /// θ for `bh`, the order for `fmm`, 0 for `direct`.
    pub param: f64,
    pub n: usize,
    pub time_ms: f64,
    pub time_min_ms: f64,
    pub time_max_ms: f64,
    /// Root-mean-square force error relative to the root-mean-square force.
    pub rms_error: f64,
    /// Largest relative force error on any single body.
    pub max_error: f64,
}

/// A whole sweep: the header lines and the rows.
#[derive(Debug)]
pub struct Results {
    pub meta: Vec<(String, String)>,
    pub rows: Vec<Row>,
}

impl Results {
    /// Wraps `rows` with the current commit, the run's settings (`settings`, such
    /// as the number of steps) and this machine's description.
    pub fn new(settings: Vec<(String, String)>, rows: Vec<Row>) -> Results {
        let mut meta = vec![("commit".to_string(), commit_label())];
        meta.extend(settings);
        meta.extend(machine_info());
        Results { meta, rows }
    }

    /// The value of the header line `key`, if present.
    pub fn get(&self, key: &str) -> Option<&str> {
        self.meta
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    /// The commit this was run on, with `-dirty` if the tree had changes.
    pub fn commit(&self) -> &str {
        self.get("commit").unwrap_or("unknown")
    }

    /// The file contents: the `# key: value` lines, the column names, the rows.
    pub fn to_text(&self) -> String {
        let mut text = String::new();
        for (k, v) in &self.meta {
            text += &format!("# {k}: {v}\n");
        }
        text += HEADER;
        text.push('\n');
        for r in &self.rows {
            text += &format!(
                "{},{},{},{:.4},{:.4},{:.4},{:e},{:e}\n",
                r.method,
                r.param,
                r.n,
                r.time_ms,
                r.time_min_ms,
                r.time_max_ms,
                r.rms_error,
                r.max_error
            );
        }
        text
    }

    /// Writes the file, creating its directory if needed.
    pub fn write(&self, path: &str) -> Result<(), String> {
        if let Some(dir) = Path::new(path).parent() {
            fs::create_dir_all(dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
        }
        fs::write(path, self.to_text()).map_err(|e| format!("cannot write {path}: {e}"))
    }

    /// Reads a file written by [`Results::write`].
    pub fn read(path: &str) -> Result<Results, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
        Results::parse(&text, path)
    }

    /// Parses the contents of a results file. `path` is only used in messages.
    pub fn parse(text: &str, path: &str) -> Result<Results, String> {
        let mut meta = Vec::new();
        let mut rows = Vec::new();
        let mut seen_header = false;
        for (i, line) in text.lines().enumerate() {
            let at = |msg: &str| format!("{path}:{}: {msg}", i + 1);
            if let Some(rest) = line.strip_prefix("# ") {
                if let Some((k, v)) = rest.split_once(": ") {
                    meta.push((k.to_string(), v.to_string()));
                }
            } else if line.trim().is_empty() {
                continue;
            } else if !seen_header {
                if line != HEADER {
                    return Err(at(
                        "unrecognized columns (a results file from an older version?)",
                    ));
                }
                seen_header = true;
            } else {
                let f: Vec<&str> = line.split(',').collect();
                if f.len() != 8 {
                    return Err(at("expected 8 fields"));
                }
                let num = |j: usize| -> Result<f64, String> {
                    f[j].parse()
                        .map_err(|_| at(&format!("bad number `{}`", f[j])))
                };
                rows.push(Row {
                    method: f[0].to_string(),
                    param: num(1)?,
                    n: f[2].parse().map_err(|_| at("bad N"))?,
                    time_ms: num(3)?,
                    time_min_ms: num(4)?,
                    time_max_ms: num(5)?,
                    rms_error: num(6)?,
                    max_error: num(7)?,
                });
            }
        }
        if !seen_header {
            return Err(format!("{path}: no column header"));
        }
        Ok(Results { meta, rows })
    }
}

/// The short commit hash, with `-dirty` appended if the working tree has changes.
fn commit_label() -> String {
    let git = |args: &[&str]| {
        Command::new("git")
            .args(args)
            .output()
            .ok()
            .filter(|o| o.status.success())
            .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
    };
    let hash = git(&["rev-parse", "--short", "HEAD"]).unwrap_or("unknown".into());
    match git(&["status", "--porcelain"]) {
        Some(s) if !s.is_empty() => format!("{hash}-dirty"),
        _ => hash,
    }
}

/// The value after the colon on the first line of `path` that starts with `key`.
fn proc_field(path: &str, key: &str) -> Option<String> {
    fs::read_to_string(path)
        .ok()?
        .lines()
        .find(|l| l.starts_with(key))?
        .split_once(':')
        .map(|(_, v)| v.trim().to_string())
}

/// What this machine is. Linux-only fields read `unknown` elsewhere.
///
/// The CPU governor is included because `powersave` can change timings by a
/// large factor.
fn machine_info() -> Vec<(String, String)> {
    let unknown = || "unknown".to_string();
    let cpu = proc_field("/proc/cpuinfo", "model name").unwrap_or_else(unknown);
    let mem_gib = proc_field("/proc/meminfo", "MemTotal")
        .and_then(|v| v.split_whitespace().next()?.parse::<f64>().ok())
        .map(|kb| format!("{:.1}", kb / 1024.0 / 1024.0))
        .unwrap_or_else(unknown);
    let governor = fs::read_to_string("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
        .map(|s| s.trim().to_string())
        .unwrap_or_else(|_| unknown());
    let cores = std::thread::available_parallelism()
        .map(|n| n.get().to_string())
        .unwrap_or_else(|_| unknown());
    let build = if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    };
    [
        ("cpu", cpu),
        ("cores", cores),
        ("mem_gib", mem_gib),
        ("governor", governor),
        (
            "os",
            format!("{} {}", std::env::consts::OS, std::env::consts::ARCH),
        ),
        ("build", build.to_string()),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(method: &str, param: f64, n: usize, time: f64) -> Row {
        Row {
            method: method.to_string(),
            param,
            n,
            time_ms: time,
            time_min_ms: time * 0.9,
            time_max_ms: time * 1.1,
            rms_error: 1.5e-3,
            max_error: 2.5e-2,
        }
    }

    fn sample() -> Results {
        Results {
            meta: vec![
                ("commit".to_string(), "abc1234".to_string()),
                ("steps".to_string(), "3".to_string()),
            ],
            rows: vec![row("direct", 0.0, 1000, 12.5), row("bh", 0.5, 1000, 3.25)],
        }
    }

    #[test]
    fn writing_then_reading_gives_the_same_results() {
        let original = sample();
        let back = Results::parse(&original.to_text(), "test").unwrap();
        assert_eq!(back.meta, original.meta);
        assert_eq!(back.rows.len(), 2);
        let (a, b) = (&original.rows[1], &back.rows[1]);
        assert_eq!((&a.method, a.param, a.n), (&b.method, b.param, b.n));
        // times are written to 4 decimals, errors in full
        assert!((a.time_ms - b.time_ms).abs() < 1e-4);
        assert_eq!(a.rms_error, b.rms_error);
        assert_eq!(a.max_error, b.max_error);
    }

    #[test]
    fn the_commit_is_read_from_the_header() {
        assert_eq!(sample().commit(), "abc1234");
        assert_eq!(sample().get("steps"), Some("3"));
        assert_eq!(sample().get("nope"), None);
    }

    #[test]
    fn a_missing_commit_reads_as_unknown() {
        let r = Results {
            meta: vec![],
            rows: vec![],
        };
        assert_eq!(r.commit(), "unknown");
    }

    #[test]
    fn new_records_the_commit_the_settings_and_the_machine() {
        let r = Results::new(vec![("steps".to_string(), "3".to_string())], vec![]);
        assert!(r.get("commit").is_some());
        assert_eq!(r.get("steps"), Some("3"));
        for key in ["cpu", "cores", "mem_gib", "governor", "os", "build"] {
            assert!(r.get(key).is_some(), "missing {key}");
        }
        let expected = if cfg!(debug_assertions) {
            "debug"
        } else {
            "release"
        };
        assert_eq!(r.get("build"), Some(expected));
    }

    #[test]
    fn a_file_without_the_column_header_is_rejected() {
        let err = Results::parse("# commit: x\n", "f.csv").unwrap_err();
        assert!(err.contains("no column header"), "{err}");
    }

    #[test]
    fn a_file_from_an_older_version_is_rejected_with_the_reason() {
        let old =
            "commit,method,param,n,time_ms,rms_error,max_error\nabc,bh,0.5,100,1.0,1e-3,1e-2\n";
        let err = Results::parse(old, "old.csv").unwrap_err();
        assert!(
            err.contains("old.csv:1") && err.contains("unrecognized"),
            "{err}"
        );
    }

    #[test]
    fn a_short_row_is_rejected_with_its_line_number() {
        let text = format!("# commit: x\n{HEADER}\nbh,0.5,100\n");
        let err = Results::parse(&text, "f.csv").unwrap_err();
        assert!(err.contains("f.csv:3") && err.contains("8 fields"), "{err}");
    }

    #[test]
    fn a_bad_number_is_rejected_with_the_text() {
        let text = format!("{HEADER}\nbh,0.5,100,fast,1,1,1e-3,1e-2\n");
        let err = Results::parse(&text, "f.csv").unwrap_err();
        assert!(err.contains("f.csv:2") && err.contains("fast"), "{err}");
    }

    #[test]
    fn blank_lines_and_comment_lines_without_a_value_are_ignored() {
        let text = format!("# just a note\n\n{HEADER}\n\nbh,0.5,100,1,1,1,1e-3,1e-2\n");
        let r = Results::parse(&text, "f.csv").unwrap();
        assert_eq!(r.rows.len(), 1);
        assert!(r.meta.is_empty());
    }

    #[test]
    fn reading_a_file_that_does_not_exist_names_it() {
        let err = Results::read("/nonexistent/dir/results.csv").unwrap_err();
        assert!(err.contains("/nonexistent/dir/results.csv"), "{err}");
    }
}
