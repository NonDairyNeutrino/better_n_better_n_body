//! Direct summation, run once. See `direct --help`.
use better_n_better_n_body::{
    cli::{self, Command},
    direct,
};

fn main() {
    let args = Command {
        summary: "direct: run direct summation once and print the time.",
        usage: "direct [OPTIONS]",
        options: cli::problem_options(),
        positional: false,
    }
    .args();
    let problem = args.problem();
    cli::run("direct", &problem, |b| {
        direct::simulate(b, problem.dt, problem.total_time)
    });
}
