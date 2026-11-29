//! Direct summation, run once. See `direct --help`.
use better_n_better_n_body::{
    cli::{self, Args},
    direct,
};

fn main() {
    cli::help_if_asked(|| {
        format!(
            "direct: run direct summation once and print the time.

Usage: direct [OPTIONS]

Options:
{}
{}",
            cli::PROBLEM_OPTIONS,
            cli::HELP_OPTION
        )
    });
    let problem = Args::from_env().problem();
    cli::run("direct", &problem, |b| {
        direct::simulate(b, problem.dt, problem.total_time)
    });
}
