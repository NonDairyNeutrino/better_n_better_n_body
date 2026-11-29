//! Barnes-Hut, run once. Usage: `bh [--theta 0.5] [--n N] [--seed S] [--dt DT] [--total-time T]`
use better_n_better_n_body::{barnes_hut, cli::Args};

fn main() {
    let args = Args::from_env();
    let problem = args.problem();
    let theta: f64 = args.get("theta", 0.5);
    better_n_better_n_body::cli::run(&format!("bh theta={theta}"), &problem, |b| {
        barnes_hut::simulate(b, problem.dt, problem.total_time, theta)
    });
}
