//! Fast Multipole Method, run once. See `fmm --help`.
use better_n_better_n_body::{
    cli::{self, Command, Opt},
    fmm,
};

fn main() {
    let mut options = vec![
        Opt::value(
            "order",
            "P",
            "expansion order: higher is slower and more accurate (default 5)",
        ),
        Opt::value(
            "leaf-limit",
            "L",
            "split a cell only above L bodies (default 128)",
        ),
    ];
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
    let leaf_limit: usize = args.get("leaf-limit", fmm::MAX_LEAF_BODIES);
    cli::run(&format!("fmm order={order}"), &problem, |b| {
        fmm::simulate_with_leaf_limit(b, problem.dt, problem.total_time, order, leaf_limit)
    });
}
