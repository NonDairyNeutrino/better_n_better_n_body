//! Compares two saved sweeps and draws plots.
//!
//! Usage:
//! - `compare NEW.csv`: compare against the default baseline, `results/baseline.csv`.
//! - `compare BASELINE.csv NEW.csv`: compare two named files.
//!
//! Plots go to `--out` (default `plots`). See [`better_n_better_n_body::eval::report`].
use better_n_better_n_body::eval::{
    report,
    results::{DEFAULT_BASELINE, Results},
};

fn run() -> Result<(), String> {
    let mut out = "plots".to_string();
    let mut files: Vec<String> = Vec::new();
    let mut it = std::env::args().skip(1);
    while let Some(a) = it.next() {
        if a == "--out" {
            out = it.next().ok_or("missing value for --out")?;
        } else {
            files.push(a);
        }
    }
    let (baseline, new) = match files.as_slice() {
        [new] => (DEFAULT_BASELINE, new.as_str()),
        [baseline, new] => (baseline.as_str(), new.as_str()),
        _ => return Err("usage: compare [--out DIR] [BASELINE.csv] NEW.csv".to_string()),
    };
    report::compare(&Results::read(baseline)?, &Results::read(new)?, &out)
}

fn main() {
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
