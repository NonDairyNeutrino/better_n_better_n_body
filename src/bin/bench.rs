//! Runs the sweep and writes `results/<commit>.csv`, without comparing. See `bench --help`.
//!
//! Most of the time you want the default command (`cargo run --release`), which
//! also compares the result with the baseline. See [`better_n_better_n_body::eval::sweep`].
use better_n_better_n_body::{
    cli::{Command, Opt},
    eval::{results::Results, sweep},
};

fn main() {
    let mut options = sweep::options();
    options.push(Opt::value(
        "out",
        "DIR",
        "results directory (default results)",
    ));
    let args = Command {
        summary: "bench: time every method over a sweep, check each against a full direct sum,
and save the run as results/<commit>.csv. It does not compare; the default command
(cargo run --release) does that.",
        usage: "bench [OPTIONS]",
        options,
        positional: false,
    }
    .args();
    let out: String = args.get("out", "results".to_string());
    let results = {
        let config = sweep::SweepConfig::from_args(&args);
        Results::new(config.settings(), sweep::run(&config))
    };
    let path = format!("{out}/{}.csv", results.commit());
    if let Err(e) = results.write(&path) {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
    eprintln!("wrote {path}");
}
