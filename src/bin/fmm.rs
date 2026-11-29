//! Fast Multipole Method, run once. Usage: `fmm [--order 5] [--n N] [--seed S] [--dt DT] [--total-time T]`
use better_n_better_n_body::{cli::Args, fmm};

fn main() {
    let args = Args::from_env();
    let problem = args.problem();
    let order: usize = args.get("order", 5);
    better_n_better_n_body::cli::run(&format!("fmm order={order}"), &problem, |b| {
        fmm::simulate(b, problem.dt, problem.total_time, order)
    });
}
