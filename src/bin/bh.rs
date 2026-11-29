//! Barnes-Hut, run once. See `bh --help`.
use better_n_better_n_body::{
    barnes_hut,
    cli::{self, Command, Opt},
};

fn main() {
    let mut options = vec![Opt::value(
        "theta",
        "T",
        "opening angle: smaller is slower and more accurate (default 0.5)",
    )];
    options.extend(cli::problem_options());
    let args = Command {
        summary: "bh: run Barnes-Hut once and print the time.",
        usage: "bh [OPTIONS]",
        options,
        positional: false,
    }
    .args();
    let problem = args.problem();
    let theta: f64 = args.get("theta", 0.5);
    cli::run(&format!("bh theta={theta}"), &problem, |b| {
        barnes_hut::simulate(b, problem.dt, problem.total_time, theta)
    });
}
