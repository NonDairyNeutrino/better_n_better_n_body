//! Fast Multipole Method, run once. See `fmm --help`.
use better_n_better_n_body::{
    cli::{self, Command, Opt},
    fmm,
};

fn main() {
    let mut options = vec![Opt::value(
        "order",
        "P",
        "expansion order: higher is slower and more accurate (default 5)",
    )];
    options.extend(cli::problem_options());
    let args = Command {
        summary: "fmm: run the Fast Multipole Method once and print the time.",
        usage: "fmm [OPTIONS]",
        options,
        positional: false,
    }
    .args();
    let problem = args.problem();
    let order: usize = args.get("order", 5);
    cli::run(&format!("fmm order={order}"), &problem, |b| {
        fmm::simulate(b, problem.dt, problem.total_time, order)
    });
}
