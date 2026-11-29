//! Compares two saved sweeps and draws plots. See `compare --help`.
//!
//! Usage:
//! - `compare NEW.csv`: compare against the default baseline, `results/baseline.csv`.
//! - `compare BASELINE.csv NEW.csv`: compare two named files.
//!
//! Plots go to `--out` (default `plots`). See [`better_n_better_n_body::eval::report`].
use better_n_better_n_body::{
    cli::{Command, Opt},
    eval::{
        report,
        results::{DEFAULT_BASELINE, Results},
    },
};

fn run() -> Result<(), String> {
    let command = Command {
        summary:
            "compare: compare a new saved run with a baseline, print the tables, and draw plots.

With one file, NEW.csv is compared against results/baseline.csv.
With two, the first is the baseline.",
        usage: "compare [OPTIONS] [BASELINE.csv] NEW.csv",
        options: vec![Opt::value("out", "DIR", "plots directory (default plots)")],
        positional: true,
    };
    let args = command.args();
    let out: String = args.get("out", "plots".to_string());
    let (baseline, new) = match args.positional() {
        [new] => (DEFAULT_BASELINE, new.as_str()),
        [baseline, new] => (baseline.as_str(), new.as_str()),
        _ => return Err("expected one or two result files; see `compare --help`".to_string()),
    };
    report::compare(&Results::read(baseline)?, &Results::read(new)?, &out)
}

fn main() {
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
