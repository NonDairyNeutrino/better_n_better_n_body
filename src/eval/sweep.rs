//! Times every method over a range of N and parameters.
//!
//! Each configuration is a run of `steps` time steps (default 3), so tree
//! rebuilds and the motion of the bodies are part of what is timed. The time
//! reported is per step: the median over `repeats` runs of the run's total time
//! divided by `steps` (the fastest and slowest are kept too).
//!
//! The error compares each method with a full direct sum over every body, run
//! for the same number of steps and repeated like the others. It is measured on
//! the mean acceleration over the run, recovered from the velocity change:
//! `a = (v_after - v_before) / (steps * dt)`. With one step that is exactly the
//! force error; with more it also includes the drift of the trajectories.

use super::results::Row;
use crate::{
    barnes_hut,
    cli::{Args, DEFAULT_DT, DEFAULT_HALF_WIDTH, DEFAULT_SEED, Opt, Problem},
    direct, fmm,
    shared::{Body, Vec3},
};
use std::{fmt::Debug, str::FromStr, time::Instant};

/// The default values of N: a 1-2-5 series, three per decade, so the time-against-N
/// curves bend gradually instead of showing only a few corners.
const DEFAULT_NS: &str = "1000,2000,5000,10000,20000,50000,100000";
const DEFAULT_THETAS: &str = "0.3,0.5,0.7,1.0";
const DEFAULT_ORDERS: &str = "2,4,6,8";
const DEFAULT_REPEATS: usize = 3;
const DEFAULT_STEPS: usize = 3;

/// Every option the sweep reads, with its default, for [`Command`](crate::cli::Command) to check and
/// document. It does not include `--n` or `--total-time`: the sweep takes its
/// sizes from `--ns` and its length from `--steps`.
pub fn options() -> Vec<Opt> {
    vec![
        Opt::value("ns", "LIST", format!("values of N (default {DEFAULT_NS})")),
        Opt::value(
            "thetas",
            "LIST",
            format!("Barnes-Hut opening angles (default {DEFAULT_THETAS})"),
        ),
        Opt::value(
            "orders",
            "LIST",
            format!("FMM expansion orders (default {DEFAULT_ORDERS})"),
        ),
        Opt::value(
            "leaf-limit",
            "L",
            format!(
                "FMM: split a cell only above L bodies (default {})",
                fmm::MAX_LEAF_BODIES
            ),
        ),
        Opt::value(
            "repeats",
            "R",
            format!("runs per configuration; the median is kept (default {DEFAULT_REPEATS})"),
        ),
        Opt::value(
            "steps",
            "K",
            format!("time steps per run (default {DEFAULT_STEPS})"),
        ),
        Opt::value(
            "dt",
            "DT",
            format!("time step size (default {DEFAULT_DT:?})"),
        ),
        Opt::value("seed", "S", format!("random seed (default {DEFAULT_SEED})")),
        Opt::value(
            "half-width",
            "W",
            format!("half-width of the cube the bodies fill (default {DEFAULT_HALF_WIDTH:?})"),
        ),
    ]
}

/// What to sweep over.
pub struct SweepConfig {
    pub base: Problem,
    pub ns: Vec<usize>,
    pub thetas: Vec<f64>,
    pub orders: Vec<usize>,
    /// FMM leaf limit: a cell is split only when it holds more bodies than this.
    pub leaf_limit: usize,
    /// Runs per configuration; at least 1.
    pub repeats: usize,
    /// Time steps per run; at least 1.
    pub steps: usize,
}

impl SweepConfig {
    /// Reads `--ns`, `--thetas`, `--orders`, `--repeats` (default 3) and
    /// `--steps` (default 3), plus the shared problem options.
    pub fn from_args(args: &Args) -> SweepConfig {
        SweepConfig {
            base: args.problem(),
            ns: list(args, "ns", DEFAULT_NS),
            thetas: list(args, "thetas", DEFAULT_THETAS),
            orders: list(args, "orders", DEFAULT_ORDERS),
            leaf_limit: args.get::<usize>("leaf-limit", fmm::MAX_LEAF_BODIES).max(1),
            repeats: args.get::<usize>("repeats", DEFAULT_REPEATS).max(1),
            steps: args.get::<usize>("steps", DEFAULT_STEPS).max(1),
        }
    }

    /// The settings that change what the numbers mean, for the results header.
    /// A baseline recorded with different ones is not comparable.
    pub fn settings(&self) -> Vec<(String, String)> {
        [
            ("leaf_limit", self.leaf_limit.to_string()),
            ("steps", self.steps.to_string()),
            ("repeats", self.repeats.to_string()),
            ("dt", self.base.dt.to_string()),
            ("seed", self.base.seed.to_string()),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect()
    }
}

/// Parses `--key a,b,c` into a list.
fn list<T: FromStr>(args: &Args, key: &str, default: &str) -> Vec<T>
where
    T::Err: Debug,
{
    args.get::<String>(key, default.to_string())
        .split(',')
        .map(|s| s.trim().parse().expect("bad list element"))
        .collect()
}

/// Median, fastest and slowest of the runs, in milliseconds.
struct Timing {
    median: f64,
    min: f64,
    max: f64,
}

/// The mean acceleration of each body over a run of duration `duration`.
fn accelerations(before: &[Body], after: &[Body], duration: f64) -> Vec<Vec3> {
    before
        .iter()
        .zip(after)
        .map(|(b, a)| std::array::from_fn(|i| (a.vel[i] - b.vel[i]) / duration))
        .collect()
}

fn norm(v: &Vec3) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// (RMS error relative to the RMS reference size, worst per-body relative error).
fn errors(reference: &[Vec3], approx: &[Vec3]) -> (f64, f64) {
    let (mut num, mut den, mut worst) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (r, a) in reference.iter().zip(approx) {
        let diff: Vec3 = std::array::from_fn(|i| a[i] - r[i]);
        let (d, s) = (norm(&diff), norm(r));
        num += d * d;
        den += s * s;
        worst = worst.max(d / s);
    }
    ((num / den).sqrt(), worst)
}

/// Runs `simulate` (a whole run of `steps` steps of size `dt`) on a fresh copy
/// of `initial`, `repeats` times.
///
/// Returns the per-step timing and the mean accelerations from the last run. The
/// runs are deterministic, so the accelerations are the same every time.
fn measure(
    initial: &[Body],
    dt: f64,
    steps: usize,
    repeats: usize,
    simulate: &dyn Fn(&mut [Body]),
) -> (Timing, Vec<Vec3>) {
    let mut times: Vec<f64> = Vec::with_capacity(repeats);
    let mut acc = Vec::new();
    for _ in 0..repeats {
        let mut bodies: Vec<Body> = initial.to_vec();
        let start = Instant::now();
        simulate(&mut bodies);
        times.push(start.elapsed().as_secs_f64() * 1e3 / steps as f64);
        acc = accelerations(initial, &bodies, steps as f64 * dt);
    }
    times.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let timing = Timing {
        median: times[times.len() / 2],
        min: times[0],
        max: times[times.len() - 1],
    };
    (timing, acc)
}

/// Runs the whole sweep. Progress goes to standard error.
pub fn run(config: &SweepConfig) -> Vec<Row> {
    let dt: f64 = config.base.dt;
    let (steps, repeats) = (config.steps, config.repeats);
    // The `simulate` functions take a total time and round `total / dt` down.
    // Asking for half a step more than `steps` steps avoids a floating-point
    // result like 2.9999999999999996 rounding down to 2.
    let total_time: f64 = (steps as f64 + 0.5) * dt;
    let mut rows: Vec<Row> = Vec::new();
    let mut push = |method: &str, param: f64, n: usize, t: Timing, rms: f64, max: f64| {
        rows.push(Row {
            method: method.to_string(),
            param,
            n,
            time_ms: t.median,
            time_min_ms: t.min,
            time_max_ms: t.max,
            rms_error: rms,
            max_error: max,
        });
    };

    for &n in &config.ns {
        let initial: Vec<Body> = Problem {
            n,
            ..config.base.clone()
        }
        .bodies();
        eprintln!("n = {n}: direct (reference), {repeats} runs of {steps} steps");
        let (t, reference) = measure(&initial, dt, steps, repeats, &|b| {
            direct::simulate(b, dt, total_time)
        });
        push("direct", 0.0, n, t, 0.0, 0.0);

        for &theta in &config.thetas {
            eprintln!("n = {n}: bh theta = {theta}");
            let (t, acc) = measure(&initial, dt, steps, repeats, &|b| {
                barnes_hut::simulate(b, dt, total_time, theta)
            });
            let (rms, max) = errors(&reference, &acc);
            push("bh", theta, n, t, rms, max);
        }
        for &order in &config.orders {
            eprintln!("n = {n}: fmm order = {order}");
            let (t, acc) = measure(&initial, dt, steps, repeats, &|b| {
                fmm::simulate_with_leaf_limit(b, dt, total_time, order, config.leaf_limit)
            });
            let (rms, max) = errors(&reference, &acc);
            push("fmm", order as f64, n, t, rms, max);
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::Command;

    fn body_with_velocity(vel: Vec3) -> Body {
        Body { vel, ..Body::new() }
    }

    #[test]
    fn identical_accelerations_have_zero_error() {
        let a: Vec<Vec3> = vec![[1.0, 2.0, 3.0], [-4.0, 0.5, 0.0]];
        assert_eq!(errors(&a, &a), (0.0, 0.0));
    }

    #[test]
    fn a_ten_percent_error_reads_as_ten_percent() {
        let reference: Vec<Vec3> = vec![[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        let approx: Vec<Vec3> = vec![[1.1, 0.0, 0.0], [0.0, 2.2, 0.0]];
        let (rms, max) = errors(&reference, &approx);
        assert!((rms - 0.1).abs() < 1e-12, "rms {rms}");
        assert!((max - 0.1).abs() < 1e-12, "max {max}");
    }

    #[test]
    fn rms_is_relative_to_the_whole_field_but_max_is_per_body() {
        // one tiny acceleration with a large relative error beside a large exact one
        let reference: Vec<Vec3> = vec![[100.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let approx: Vec<Vec3> = vec![[100.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let (rms, max) = errors(&reference, &approx);
        assert!(rms < 0.01, "rms {rms}");
        assert!((max - 1.0).abs() < 1e-12, "max {max}");
    }

    #[test]
    fn the_error_ignores_the_sign_of_the_difference() {
        let reference: Vec<Vec3> = vec![[1.0, 0.0, 0.0]];
        let high: Vec<Vec3> = vec![[1.2, 0.0, 0.0]];
        let low: Vec<Vec3> = vec![[0.8, 0.0, 0.0]];
        assert_eq!(errors(&reference, &high).0, errors(&reference, &low).0);
    }

    #[test]
    fn acceleration_is_the_velocity_change_over_the_duration() {
        let before = vec![body_with_velocity([1.0, 0.0, 0.0])];
        let after = vec![body_with_velocity([1.6, -0.3, 0.0])];
        let acc = accelerations(&before, &after, 0.3);
        assert!((acc[0][0] - 2.0).abs() < 1e-12);
        assert!((acc[0][1] + 1.0).abs() < 1e-12);
        assert_eq!(acc[0][2], 0.0);
    }

    #[test]
    fn measure_recovers_the_acceleration_over_all_the_steps() {
        // a fake run that adds 0.6 to every x velocity: over 3 steps of 0.1 that
        // is a mean acceleration of 0.6 / 0.3 = 2
        let initial = vec![Body::new(), Body::new()];
        let (_, acc) = measure(&initial, 0.1, 3, 1, &|bodies: &mut [Body]| {
            for b in bodies.iter_mut() {
                b.vel[0] += 0.6;
            }
        });
        assert!(acc.iter().all(|a| (a[0] - 2.0).abs() < 1e-12));
    }

    #[test]
    fn measure_does_not_touch_the_initial_bodies() {
        let initial = vec![Body::new()];
        measure(&initial, 0.1, 1, 3, &|b: &mut [Body]| b[0].vel[0] += 1.0);
        assert_eq!(initial[0].vel, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn the_timing_is_ordered_and_per_step() {
        let initial = vec![Body::new()];
        let sleep = |_: &mut [Body]| std::thread::sleep(std::time::Duration::from_millis(20));
        let (t, _) = measure(&initial, 0.1, 4, 3, &sleep);
        assert!(t.min <= t.median && t.median <= t.max);
        // 20 ms of work over 4 steps is about 5 ms per step, not 20
        assert!(t.median >= 4.9 && t.median < 12.0, "median {}", t.median);
    }

    fn tiny_config(n: usize, steps: usize, orders: Vec<usize>) -> SweepConfig {
        SweepConfig {
            base: Problem {
                n: 0,
                seed: 1,
                dt: 0.05,
                total_time: 1.0,
                half_width: 1.0,
            },
            ns: vec![n],
            thetas: vec![0.3, 0.9],
            orders,
            leaf_limit: fmm::MAX_LEAF_BODIES,
            repeats: 1,
            steps,
        }
    }

    #[test]
    fn a_sweep_has_one_row_per_configuration() {
        let rows = run(&tiny_config(150, 1, vec![2, 4]));
        let count = |m: &str| rows.iter().filter(|r| r.method == m).count();
        assert_eq!((count("direct"), count("bh"), count("fmm")), (1, 2, 2));
        assert!(rows.iter().all(|r| r.n == 150));
    }

    #[test]
    fn the_direct_row_is_its_own_reference() {
        let rows = run(&tiny_config(150, 1, vec![2]));
        let direct = rows.iter().find(|r| r.method == "direct").unwrap();
        assert_eq!((direct.rms_error, direct.max_error), (0.0, 0.0));
        assert_eq!(direct.param, 0.0);
    }

    #[test]
    fn a_tighter_setting_gives_a_smaller_error() {
        // N = 1500, not smaller: below about 128 bodies per cell the FMM tree has no
        // well-separated cells, so everything is summed directly and the error is
        // round-off at every order (3.7e-16 at N = 150).
        let rows = run(&tiny_config(1500, 1, vec![2, 6]));
        let err = |m: &str, p: f64| {
            rows.iter()
                .find(|r| r.method == m && r.param == p)
                .unwrap()
                .rms_error
        };
        assert!(err("bh", 0.3) < err("bh", 0.9));
        assert!(err("fmm", 6.0) < err("fmm", 2.0));
        assert!(err("bh", 0.9) > 0.0 && err("bh", 0.9) < 0.5);
    }

    #[test]
    fn a_multi_step_sweep_runs_the_requested_number_of_steps() {
        // If 3 steps were rounded down to 2 the mean acceleration would differ, so
        // compare the direct reference at 3 steps with a hand-run of 3 steps.
        let config = tiny_config(150, 3, vec![2]);
        let rows = run(&config);
        assert!(
            rows.iter()
                .all(|r| r.rms_error.is_finite() && r.time_ms > 0.0)
        );

        let initial = Problem {
            n: 150,
            ..config.base.clone()
        }
        .bodies();
        let mut by_hand = initial.clone();
        for _ in 0..3 {
            direct::simulate_step(&mut by_hand, config.base.dt);
        }
        let mut by_simulate = initial.clone();
        direct::simulate(&mut by_simulate, 0.05, 3.5 * 0.05);
        assert_eq!(by_hand, by_simulate);
    }

    #[test]
    fn the_settings_are_recorded_for_the_results_header() {
        let settings = tiny_config(150, 3, vec![2]).settings();
        let get = |k: &str| {
            settings
                .iter()
                .find(|(key, _)| key == k)
                .map(|(_, v)| v.as_str())
        };
        assert_eq!(
            get("leaf_limit"),
            Some(fmm::MAX_LEAF_BODIES.to_string().as_str())
        );
        assert_eq!(get("steps"), Some("3"));
        assert_eq!(get("repeats"), Some("1"));
        assert_eq!(get("dt"), Some("0.05"));
        assert_eq!(get("seed"), Some("1"));
    }

    #[test]
    fn the_defaults_are_three_steps_and_three_repeats() {
        let config = SweepConfig::from_args(&Args::parse(std::iter::empty()));
        assert_eq!((config.steps, config.repeats), (3, 3));
    }

    #[test]
    fn the_default_ns_are_a_dense_increasing_series() {
        let ns = SweepConfig::from_args(&Args::parse(std::iter::empty())).ns;
        assert!(ns.len() >= 7, "{ns:?}");
        assert!(ns.windows(2).all(|w| w[0] < w[1]), "{ns:?}");
        // no gap bigger than a factor of 2.5 between neighbours
        assert!(
            ns.windows(2).all(|w| w[1] as f64 / w[0] as f64 <= 2.5),
            "{ns:?}"
        );
        assert_eq!((ns[0], *ns.last().unwrap()), (1000, 100_000));
    }

    fn sweep_command() -> Command {
        Command {
            summary: "",
            usage: "",
            options: options(),
            positional: false,
        }
    }

    #[test]
    fn the_sweep_help_lists_the_real_defaults() {
        let help = sweep_command().help();
        let config = SweepConfig::from_args(&Args::parse(std::iter::empty()));
        for default in [DEFAULT_NS, DEFAULT_THETAS, DEFAULT_ORDERS] {
            assert!(help.contains(default), "{default} missing from the help");
        }
        assert!(help.contains(&format!("(default {})", config.repeats)));
        assert!(help.contains(&format!("(default {})", config.steps)));
        assert!(help.contains(&format!("(default {:?})", config.base.dt)));
        assert!(help.contains(&format!("(default {})", config.base.seed)));
    }

    #[test]
    fn every_option_the_sweep_reads_is_accepted_by_the_command_line() {
        // If `from_args` reads a key that `options` does not declare, that option
        // would be rejected as unknown, so a real sweep could not be configured.
        let argv: Vec<String> = [
            "--ns",
            "100,200",
            "--thetas",
            "0.5",
            "--orders",
            "2",
            "--repeats",
            "1",
            "--steps",
            "2",
            "--dt",
            "0.05",
            "--seed",
            "4",
            "--half-width",
            "2",
        ]
        .map(String::from)
        .to_vec();
        let args = sweep_command()
            .parse(&argv)
            .expect("a declared option was rejected");
        let config = SweepConfig::from_args(&args);
        assert_eq!(config.ns, vec![100, 200]);
        assert_eq!((config.steps, config.repeats, config.base.seed), (2, 1, 4));
        assert_eq!((config.base.dt, config.base.half_width), (0.05, 2.0));
    }

    #[test]
    fn the_sweep_rejects_options_it_ignores_and_suggests_the_right_one() {
        // `--n` and `--total-time` do nothing in a sweep; they must not be silently accepted
        let err = sweep_command()
            .parse(&["--n".to_string(), "5".to_string()])
            .err()
            .unwrap();
        assert!(err.contains("A similar option exists: --ns"), "{err}");
        assert!(
            sweep_command()
                .parse(&["--total-time".to_string(), "1".to_string()])
                .is_err()
        );
    }

    #[test]
    fn zero_steps_or_repeats_are_raised_to_one() {
        let args = Args::parse(["--steps", "0", "--repeats", "0"].map(String::from));
        let config = SweepConfig::from_args(&args);
        assert_eq!((config.steps, config.repeats), (1, 1));
    }

    #[test]
    fn lists_are_split_on_commas() {
        let args = Args::parse(["--ns", "10, 20,30"].map(String::from));
        assert_eq!(list::<usize>(&args, "ns", "1"), vec![10, 20, 30]);
        assert_eq!(list::<f64>(&args, "thetas", "0.5,1.5"), vec![0.5, 1.5]);
    }
}
