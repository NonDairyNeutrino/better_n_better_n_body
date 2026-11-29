//! Direct summation, run once. Usage: `direct [--n N] [--seed S] [--dt DT] [--total-time T]`
use better_n_better_n_body::{cli::Args, direct};

fn main() {
    let problem = Args::from_env().problem();
    better_n_better_n_body::cli::run("direct", &problem, |b| {
        direct::simulate(b, problem.dt, problem.total_time)
    });
}
