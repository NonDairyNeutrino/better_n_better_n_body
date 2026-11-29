//! Barnes-Hut, run once. See `bh --help`.
use better_n_better_n_body::{
    barnes_hut,
    cli::{self, Args},
};

fn main() {
    cli::help_if_asked(|| {
        format!(
            "bh: run Barnes-Hut once and print the time.

Usage: bh [OPTIONS]

Options:
  --theta T          opening angle: smaller is slower and more accurate (default 0.5)
{}
{}",
            cli::PROBLEM_OPTIONS,
            cli::HELP_OPTION
        )
    });
    let args = Args::from_env();
    let problem = args.problem();
    let theta: f64 = args.get("theta", 0.5);
    cli::run(&format!("bh theta={theta}"), &problem, |b| {
        barnes_hut::simulate(b, problem.dt, problem.total_time, theta)
    });
}
