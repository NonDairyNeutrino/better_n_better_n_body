//! The command line of every binary, tested by running the real executables:
//! `--help`, and the rejection of mistyped options with a suggestion.
//!
//! A binary that did not stop on `--help` or on a bad option would start a
//! simulation of 100,000 bodies, so each run has a time limit.

use std::{
    process::{Command, Stdio},
    time::{Duration, Instant},
};

struct Run {
    code: Option<i32>,
    stdout: String,
    stderr: String,
}

/// Runs `exe` with `args`; `None` if it was still running after 10 seconds
/// (it is killed).
fn run_with_limit(exe: &str, args: &[&str]) -> Option<Run> {
    let mut child = Command::new(exe)
        .args(args)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("could not start the binary");
    let start = Instant::now();
    while start.elapsed() < Duration::from_secs(10) {
        if child.try_wait().unwrap().is_some() {
            let out = child.wait_with_output().unwrap();
            return Some(Run {
                code: out.status.code(),
                stdout: String::from_utf8_lossy(&out.stdout).into(),
                stderr: String::from_utf8_lossy(&out.stderr).into(),
            });
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    let _ = child.kill();
    None
}

fn run(exe: &str, args: &[&str]) -> Run {
    run_with_limit(exe, args)
        .unwrap_or_else(|| panic!("{exe} {args:?} did not return (did it start a simulation?)"))
}

const DIRECT: &str = env!("CARGO_BIN_EXE_direct");
const BH: &str = env!("CARGO_BIN_EXE_bh");
const FMM: &str = env!("CARGO_BIN_EXE_fmm");
const BENCH: &str = env!("CARGO_BIN_EXE_bench");
const COMPARE: &str = env!("CARGO_BIN_EXE_compare");
const ANALYZE: &str = env!("CARGO_BIN_EXE_better-n-better-n-body");

const BINARIES: [(&str, &str); 6] = [
    ("direct", DIRECT),
    ("bh", BH),
    ("fmm", FMM),
    ("bench", BENCH),
    ("compare", COMPARE),
    ("better-n-better-n-body", ANALYZE),
];

// ---- --help

#[test]
fn every_binary_prints_usage_for_both_spellings_and_exits_successfully() {
    for (name, exe) in BINARIES {
        for flag in ["--help", "-h"] {
            let r = run(exe, &[flag]);
            assert_eq!(r.code, Some(0), "{name} {flag} exited with an error");
            assert!(
                r.stdout.contains("Usage:"),
                "{name} {flag} printed no usage:\n{}",
                r.stdout
            );
            assert!(
                r.stdout.contains("--help"),
                "{name} {flag} does not mention --help"
            );
        }
    }
}

#[test]
fn help_wins_over_other_arguments_even_invalid_ones() {
    let r = run(DIRECT, &["oops", "--bogus", "--help"]);
    assert_eq!(r.code, Some(0));
    assert!(r.stdout.contains("Usage:"));
}

#[test]
fn each_help_text_names_its_own_options() {
    let expect = [
        (BH, "--theta"),
        (FMM, "--order"),
        (BENCH, "--ns"),
        (BENCH, "--steps"),
        (COMPARE, "BASELINE.csv"),
        (ANALYZE, "--set-baseline"),
        (ANALYZE, "--baseline"),
        (ANALYZE, "--thetas"),
    ];
    for (exe, option) in expect {
        let r = run(exe, &["--help"]);
        assert!(
            r.stdout.contains(option),
            "{exe} --help does not mention {option}"
        );
    }
}

// ---- mistyped options

#[test]
fn a_mistyped_option_fails_with_the_similar_option_named() {
    let r = run(BH, &["--theat", "0.5"]);
    assert_eq!(r.code, Some(2), "a usage error exits with status 2");
    assert!(r.stdout.is_empty(), "nothing should have run: {}", r.stdout);
    assert!(
        r.stderr.contains("unexpected option `--theat`"),
        "{}",
        r.stderr
    );
    assert!(
        r.stderr.contains("A similar option exists: --theta"),
        "{}",
        r.stderr
    );
}

#[test]
fn each_binary_suggests_from_its_own_options() {
    let cases = [
        (FMM, "--oder", "--order"),
        (BENCH, "--stpes", "--steps"),
        (BENCH, "--thteas", "--thetas"),
        (ANALYZE, "--set-baselin", "--set-baseline"),
        (ANALYZE, "--plot", "--plots"),
        (COMPARE, "--ou", "--out"),
    ];
    for (exe, typo, expected) in cases {
        let r = run(exe, &[typo, "x"]);
        assert_eq!(r.code, Some(2), "{exe} {typo}");
        let line = format!("A similar option exists: {expected}");
        assert!(r.stderr.contains(&line), "{exe} {typo}:\n{}", r.stderr);
    }
}

#[test]
fn an_option_from_another_binary_is_not_accepted() {
    // direct has no --theta; the typo-distance to `--seed` etc. is too large to suggest anything
    let r = run(DIRECT, &["--theta", "0.5"]);
    assert_eq!(r.code, Some(2));
    assert!(
        r.stderr.contains("unexpected option `--theta`"),
        "{}",
        r.stderr
    );
    assert!(!r.stderr.contains("similar"), "{}", r.stderr);
}

#[test]
fn a_sweep_rejects_the_options_it_would_ignore() {
    let r = run(ANALYZE, &["--n", "1000"]);
    assert_eq!(r.code, Some(2));
    assert!(
        r.stderr.contains("A similar option exists: --ns"),
        "{}",
        r.stderr
    );
}

#[test]
fn a_missing_value_and_a_stray_argument_fail_cleanly() {
    let r = run(BH, &["--theta"]);
    assert_eq!(r.code, Some(2));
    assert!(r.stderr.contains("needs a value"), "{}", r.stderr);
    let r = run(BH, &["--n", "5", "oops"]);
    assert_eq!(r.code, Some(2));
    assert!(
        r.stderr.contains("unexpected argument `oops`"),
        "{}",
        r.stderr
    );
}

#[test]
fn a_correct_command_line_still_runs() {
    let r = run(BH, &["--theta", "0.5", "--n", "50", "--total-time", "0.1"]);
    assert_eq!(r.code, Some(0), "{}", r.stderr);
    assert!(r.stdout.contains("bh theta=0.5 n=50"), "{}", r.stdout);
}
