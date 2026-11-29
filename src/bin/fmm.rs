//! Fast Multipole Method, run once. See `fmm --help`.
use better_n_better_n_body::{
    cli::{self, Args},
    fmm,
};

fn main() {
    cli::help_if_asked(|| {
        format!(
            "fmm: run the Fast Multipole Method once and print the time.

Usage: fmm [OPTIONS]

Options:
  --order P          expansion order: higher is slower and more accurate (default 5)
{}
{}",
            cli::PROBLEM_OPTIONS,
            cli::HELP_OPTION
        )
    });
    let args = Args::from_env();
    let problem = args.problem();
    let order: usize = args.get("order", 5);
    cli::run(&format!("fmm order={order}"), &problem, |b| {
        fmm::simulate(b, problem.dt, problem.total_time, order)
    });
}
