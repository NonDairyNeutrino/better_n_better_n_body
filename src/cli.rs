//! Command-line handling shared by the `direct`, `bh` and `fmm` binaries.
//!
//! Every binary takes the same problem description (`--n`, `--seed`, `--dt`,
//! `--total-time`, `--half-width`) plus its own method parameter. Parsing is by
//! hand to keep the crate small. A `--flag` with no value reads as `true`.

use crate::shared::{Body, RNG};
use std::{collections::HashMap, str::FromStr, time::Instant};

/// The problem every binary solves: how many bodies, how they are scattered,
/// and how long to integrate.
#[derive(Clone)]
pub struct Problem {
    pub n: usize,
    pub seed: u64,
    pub dt: f64,
    pub total_time: f64,
    pub half_width: f64,
}

/// Parsed `--key value` pairs.
pub struct Args(HashMap<String, String>);

impl Args {
    /// Reads `--key value` pairs (or bare `--flag`s) from the process arguments.
    ///
    /// Panics with a usage hint on a malformed command line.
    pub fn from_env() -> Args {
        Args::parse(std::env::args().skip(1))
    }

    /// Reads `--key value` pairs (or bare `--flag`s) from `args`.
    ///
    /// A flag with no value, or followed by another `--key`, reads as `true`.
    /// Panics on anything that does not start with `--` where a key is expected.
    pub fn parse(args: impl IntoIterator<Item = String>) -> Args {
        let mut map: HashMap<String, String> = HashMap::new();
        let mut it = args.into_iter().peekable();
        while let Some(key) = it.next() {
            let key: &str = key
                .strip_prefix("--")
                .unwrap_or_else(|| panic!("expected --key, got `{key}`"));
            let value: String = match it.peek() {
                Some(next) if !next.starts_with("--") => it.next().unwrap(),
                _ => "true".to_string(),
            };
            map.insert(key.to_string(), value);
        }
        Args(map)
    }

    /// The value of `--key` parsed as `T`, or `default` if it was not given.
    pub fn get<T: FromStr>(&self, key: &str, default: T) -> T {
        match self.0.get(key) {
            None => default,
            Some(v) => v
                .parse()
                .unwrap_or_else(|_| panic!("could not parse --{key} {v}")),
        }
    }

    /// The shared problem description, with defaults matching the old `main`.
    pub fn problem(&self) -> Problem {
        Problem {
            n: self.get("n", 100_000),
            seed: self.get("seed", 0),
            dt: self.get("dt", 0.1),
            total_time: self.get("total-time", 1.0),
            half_width: self.get("half-width", 1.0),
        }
    }
}

impl Problem {
    /// The initial bodies: reproducible for a given `seed`.
    pub fn bodies(&self) -> Vec<Body> {
        let mut rng: RNG = RNG::new(self.seed);
        (0..self.n)
            .map(|_| Body::rand(&mut rng, self.half_width))
            .collect()
    }
}

/// Runs `simulate` on the problem's bodies and prints one summary line.
///
/// `label` names the method and its parameter, e.g. `fmm order=5`.
pub fn run(label: &str, problem: &Problem, simulate: impl FnOnce(&mut [Body])) {
    let mut bodies: Vec<Body> = problem.bodies();
    let start: Instant = Instant::now();
    simulate(&mut bodies);
    let elapsed = start.elapsed();
    println!("{label} n={} time={:?}", problem.n, elapsed);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(list: &[&str]) -> Args {
        Args::parse(list.iter().map(|s| s.to_string()))
    }

    #[test]
    fn key_value_pairs_are_parsed_by_type() {
        let a = args(&["--n", "500", "--theta", "0.25"]);
        assert_eq!(a.get::<usize>("n", 0), 500);
        assert_eq!(a.get::<f64>("theta", 0.0), 0.25);
    }

    #[test]
    fn missing_keys_fall_back_to_the_default() {
        let a = args(&[]);
        assert_eq!(a.get::<usize>("n", 7), 7);
    }

    #[test]
    fn a_bare_flag_reads_as_true() {
        let a = args(&["--set-baseline"]);
        assert!(a.get("set-baseline", false));
    }

    #[test]
    fn a_flag_before_another_key_does_not_swallow_it() {
        let a = args(&["--set-baseline", "--n", "10"]);
        assert!(a.get("set-baseline", false));
        assert_eq!(a.get::<usize>("n", 0), 10);
    }

    #[test]
    fn a_negative_number_is_a_value_not_a_key() {
        let a = args(&["--shift", "-1.5"]);
        assert_eq!(a.get::<f64>("shift", 0.0), -1.5);
    }

    #[test]
    fn the_problem_defaults_match_the_documented_ones() {
        let p = args(&[]).problem();
        assert_eq!((p.n, p.seed), (100_000, 0));
        assert_eq!((p.dt, p.total_time, p.half_width), (0.1, 1.0, 1.0));
    }

    #[test]
    fn the_same_seed_gives_the_same_bodies() {
        let p = args(&["--n", "20", "--seed", "3"]).problem();
        assert_eq!(p.bodies(), p.bodies());
        let q = args(&["--n", "20", "--seed", "4"]).problem();
        assert_ne!(p.bodies(), q.bodies());
    }

    #[test]
    #[should_panic(expected = "expected --key")]
    fn a_stray_value_is_rejected() {
        args(&["--n", "5", "oops"]);
    }
}
