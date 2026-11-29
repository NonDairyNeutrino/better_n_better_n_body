//! The analyze command: run the sweep, save it, and compare it with the baseline.
//!
//! ```sh
//! cargo run --release                    # sweep, save results/<commit>.csv, compare to results/baseline.csv
//! cargo run --release -- --set-baseline  # sweep and save the result as the new baseline
//! ```
//!
//! Options: the sweep options of `bench` (`--ns`, `--thetas`, `--orders`,
//! `--repeats`, `--dt`, `--seed`), plus `--out DIR` for results (default
//! `results`), `--plots DIR` for plots (default `plots`) and `--baseline FILE`
//! (default `results/baseline.csv`).
//!
//! The comparison is also available on its own as `compare`. See `--help`.
use better_n_better_n_body::{
    cli::{self, Args},
    eval::{
        report,
        results::{DEFAULT_BASELINE, Results},
        sweep::{self, SweepConfig},
    },
};
use std::path::Path;

fn run() -> Result<(), String> {
    let args = Args::from_env();
    let config = SweepConfig::from_args(&args);
    let out: String = args.get("out", "results".to_string());
    let plots: String = args.get("plots", "plots".to_string());
    let baseline_path: String = args.get("baseline", DEFAULT_BASELINE.to_string());

    if cfg!(debug_assertions) {
        eprintln!("warning: this is a debug build, so the timings mean little. Use --release.");
    }
    let results = Results::new(config.settings(), sweep::run(&config));
    let path = format!("{out}/{}.csv", results.commit());
    results.write(&path)?;
    eprintln!("wrote {path}");

    if args.get("set-baseline", false) {
        results.write(&baseline_path)?;
        eprintln!("saved as baseline: {baseline_path}");
    } else if Path::new(&baseline_path).exists() {
        report::compare(&Results::read(&baseline_path)?, &results, &plots)?;
    } else {
        eprintln!(
            "no baseline at {baseline_path}, so nothing to compare with. \
             Run with --set-baseline to save this run as the baseline."
        );
    }
    Ok(())
}

fn main() {
    cli::help_if_asked(|| {
        format!(
            "better-n-better-n-body: sweep every method, save the run, and compare it with
the baseline. Takes about 20 minutes with the defaults; for a quick look use
--ns 10000,100000 --steps 1 --repeats 1.

Usage: cargo run --release -- [OPTIONS]

Options:
  --set-baseline     save this run as the baseline instead of comparing
  --baseline FILE    baseline file (default {DEFAULT_BASELINE})
  --out DIR          results directory (default results)
  --plots DIR        plots directory (default plots)
{}
{}",
            sweep::sweep_options(),
            cli::HELP_OPTION
        )
    });
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
