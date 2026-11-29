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
pub struct Results {
    pub meta: Vec<(String, String)>,
    pub rows: Vec<Row>,
}

impl Results {
    /// Wraps `rows` with the current commit and this machine's description.
    pub fn new(rows: Vec<Row>) -> Results {
        let mut meta = vec![("commit".to_string(), commit_label())];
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

    /// Writes the file, creating its directory if needed.
    pub fn write(&self, path: &str) -> Result<(), String> {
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
        if let Some(dir) = Path::new(path).parent() {
            fs::create_dir_all(dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
        }
        fs::write(path, text).map_err(|e| format!("cannot write {path}: {e}"))
    }

    /// Reads a file written by [`Results::write`].
    pub fn read(path: &str) -> Result<Results, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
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
