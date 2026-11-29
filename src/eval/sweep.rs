//! Times every method over a range of N and parameters.
//!
//! Each configuration is one full time step. The time is the median over
//! `repeats` runs (the fastest and slowest are kept too). The error compares the
//! accelerations from that step with a full direct sum over every body. The
//! direct sum is also repeated, and its accelerations are the reference.
//!
//! Accelerations are recovered from the velocity change over the step:
//! `a = (v_after - v_before) / dt`.

use super::results::Row;
use crate::{
    barnes_hut,
    cli::{Args, Problem},
    direct, fmm,
    shared::{Body, Vec3},
};
use std::{fmt::Debug, str::FromStr, time::Instant};

/// What to sweep over.
pub struct SweepConfig {
    pub base: Problem,
    pub ns: Vec<usize>,
    pub thetas: Vec<f64>,
    pub orders: Vec<usize>,
    /// Runs per configuration; at least 1.
    pub repeats: usize,
}

impl SweepConfig {
    /// Reads `--ns`, `--thetas`, `--orders` and `--repeats` (default 3), plus the
    /// shared problem options.
    pub fn from_args(args: &Args) -> SweepConfig {
        SweepConfig {
            base: args.problem(),
            ns: list(args, "ns", "1000,10000,100000"),
            thetas: list(args, "thetas", "0.3,0.5,0.7,1.0"),
            orders: list(args, "orders", "2,4,6,8"),
            repeats: args.get::<usize>("repeats", 3).max(1),
        }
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

fn accelerations(before: &[Body], after: &[Body], dt: f64) -> Vec<Vec3> {
    before
        .iter()
        .zip(after)
        .map(|(b, a)| std::array::from_fn(|i| (a.vel[i] - b.vel[i]) / dt))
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

/// Runs `step` on a fresh copy of `initial` `repeats` times.
///
/// Returns the timing and the accelerations from the last run. The runs are
/// deterministic, so the accelerations are the same every time.
fn measure(
    initial: &[Body],
    dt: f64,
    repeats: usize,
    step: &dyn Fn(&mut [Body]),
) -> (Timing, Vec<Vec3>) {
    let mut times: Vec<f64> = Vec::with_capacity(repeats);
    let mut acc = Vec::new();
    for _ in 0..repeats {
        let mut bodies: Vec<Body> = initial.to_vec();
        let start = Instant::now();
        step(&mut bodies);
        times.push(start.elapsed().as_secs_f64() * 1e3);
        acc = accelerations(initial, &bodies, dt);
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
    let repeats: usize = config.repeats;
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
        eprintln!("n = {n}: direct (reference), {repeats} runs");
        let (t, reference) = measure(&initial, dt, repeats, &|b| direct::simulate_step(b, dt));
        push("direct", 0.0, n, t, 0.0, 0.0);

        for &theta in &config.thetas {
            eprintln!("n = {n}: bh theta = {theta}");
            let (t, acc) = measure(&initial, dt, repeats, &|b| {
                barnes_hut::simulate(b, dt, dt, theta)
            });
            let (rms, max) = errors(&reference, &acc);
            push("bh", theta, n, t, rms, max);
        }
        for &order in &config.orders {
            eprintln!("n = {n}: fmm order = {order}");
            let (t, acc) = measure(&initial, dt, repeats, &|b| fmm::simulate(b, dt, dt, order));
            let (rms, max) = errors(&reference, &acc);
            push("fmm", order as f64, n, t, rms, max);
        }
    }
    rows
}
