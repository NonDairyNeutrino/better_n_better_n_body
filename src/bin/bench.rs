//! Sweeps all three methods over a range of N and writes `results/<commit>.csv`.
//!
//! Usage: `bench [--ns 1000,10000,100000] [--thetas 0.3,0.5,0.7,1.0]
//!               [--orders 2,4,6,8] [--repeats 3] [--out results] [--seed 0] [--dt 0.1]`
//!
//! Each row is one (method, parameter, N) configuration. The time is the median
//! over `--repeats` of one full time step. The error compares the accelerations
//! from that step with a full direct sum over every body. The direct sum is run
//! once per N and is both the reference and the `direct` row (so it has a single
//! timing, not a median).
//!
//! Accelerations are recovered from the velocity change over the step:
//! `a = (v_after - v_before) / dt`.

use better_n_better_n_body::{
    barnes_hut,
    cli::{Args, Problem},
    direct, fmm,
    shared::{Body, Vec3},
};
use std::{fmt::Debug, fs, io::Write, process::Command, str::FromStr, time::Instant};

/// One output row.
struct Row {
    method: &'static str,
    param: f64,
    n: usize,
    time_ms: f64,
    rms_error: f64,
    max_error: f64,
}

/// Accelerations of `bodies` as recovered from the velocity change over one step.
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

/// Runs one step of `step` on a copy of `initial`; returns (milliseconds, accelerations).
fn run_once(initial: &[Body], dt: f64, step: &dyn Fn(&mut [Body])) -> (f64, Vec<Vec3>) {
    let mut bodies: Vec<Body> = initial.to_vec();
    let start = Instant::now();
    step(&mut bodies);
    let ms = start.elapsed().as_secs_f64() * 1e3;
    (ms, accelerations(initial, &bodies, dt))
}

/// The short commit hash, with `-dirty` appended if the working tree has changes.
fn commit_label() -> String {
    let git = |args: &[&str]| {
        Command::new("git")
            .args(args)
            .output()
            .ok()
            .filter(|o| o.status.success())
            .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
    };
    let hash = git(&["rev-parse", "--short", "HEAD"]).unwrap_or("unknown".into());
    match git(&["status", "--porcelain"]) {
        Some(s) if !s.is_empty() => format!("{hash}-dirty"),
        _ => hash,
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

fn main() {
    let args = Args::from_env();
    let base: Problem = args.problem();
    let ns: Vec<usize> = list(&args, "ns", "1000,10000,100000");
    let thetas: Vec<f64> = list(&args, "thetas", "0.3,0.5,0.7,1.0");
    let orders: Vec<usize> = list(&args, "orders", "2,4,6,8");
    let repeats: usize = args.get("repeats", 3);
    let out_dir: String = args.get("out", "results".to_string());
    let dt: f64 = base.dt;

    let commit: String = commit_label();
    let mut rows: Vec<Row> = Vec::new();

    // median time over `repeats` runs; accelerations from the last run
    let measure = |initial: &[Body], step: &dyn Fn(&mut [Body])| {
        let mut times = Vec::with_capacity(repeats);
        let mut acc = Vec::new();
        for _ in 0..repeats {
            let (ms, a) = run_once(initial, dt, step);
            times.push(ms);
            acc = a;
        }
        times.sort_by(|a, b| a.partial_cmp(b).unwrap());
        (times[times.len() / 2], acc)
    };

    for &n in &ns {
        let problem = Problem { n, ..base.clone() };
        let initial: Vec<Body> = problem.bodies();
        eprintln!("n = {n}: direct reference");
        let (direct_ms, reference) = run_once(&initial, dt, &|b| direct::simulate_step(b, dt));
        rows.push(Row {
            method: "direct",
            param: 0.0,
            n,
            time_ms: direct_ms,
            rms_error: 0.0,
            max_error: 0.0,
        });

        for &theta in &thetas {
            eprintln!("n = {n}: bh theta = {theta}");
            let (ms, acc) = measure(&initial, &|b| barnes_hut::simulate(b, dt, dt, theta));
            let (rms, max) = errors(&reference, &acc);
            rows.push(Row {
                method: "bh",
                param: theta,
                n,
                time_ms: ms,
                rms_error: rms,
                max_error: max,
            });
        }
        for &order in &orders {
            eprintln!("n = {n}: fmm order = {order}");
            let (ms, acc) = measure(&initial, &|b| fmm::simulate(b, dt, dt, order));
            let (rms, max) = errors(&reference, &acc);
            rows.push(Row {
                method: "fmm",
                param: order as f64,
                n,
                time_ms: ms,
                rms_error: rms,
                max_error: max,
            });
        }
    }

    fs::create_dir_all(&out_dir).expect("could not create output directory");
    let path = format!("{out_dir}/{commit}.csv");
    let mut file = fs::File::create(&path).expect("could not create results file");
    writeln!(file, "commit,method,param,n,time_ms,rms_error,max_error").unwrap();
    for r in &rows {
        writeln!(
            file,
            "{commit},{},{},{},{:.4},{:e},{:e}",
            r.method, r.param, r.n, r.time_ms, r.rms_error, r.max_error
        )
        .unwrap();
    }
    eprintln!("wrote {path}");
}
