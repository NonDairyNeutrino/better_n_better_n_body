//! Runs the sweep and writes `results/<commit>.csv`, without comparing.
//!
//! Usage: `bench [--ns 1000,2000,5000,10000,20000,50000,100000] [--thetas 0.3,0.5,0.7,1.0]
//!               [--orders 2,4,6,8] [--repeats 3] [--out results] [--seed 0] [--dt 0.1]`
//!
//! Most of the time you want the default command (`cargo run --release`), which
//! also compares the result with the baseline. See [`better_n_better_n_body::eval::sweep`].
use better_n_better_n_body::{
    cli::Args,
    eval::{results::Results, sweep},
};

fn main() {
    let args = Args::from_env();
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
