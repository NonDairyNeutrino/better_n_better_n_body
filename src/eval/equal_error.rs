//! Time at equal error.
//!
//! Comparing methods at equal *settings* is misleading: θ = 0.5 and order 4 are
//! not equally accurate. A fair comparison asks what each method costs to reach
//! the same error. The sweep gives each method a few (error, time) points, one
//! per setting. This module reads off the time at a chosen error by interpolating
//! between the two neighbouring settings, linearly on log-log axes, which is
//! how both curves bend (error falls as a power of the cost).
//!
//! The answer is approximate, because the curve between two settings is only
//! roughly a straight line on log-log axes. It is never extrapolated: a target
//! outside the swept errors has no answer.

use super::results::Results;
use std::collections::BTreeSet;

/// The RMS force errors at which methods are compared.
pub const TARGET_ERRORS: [f64; 3] = [1e-2, 3e-3, 1e-3];

/// The time at which a curve of `(error, time)` points reaches `target`, or
/// `None` if `target` is outside the errors the points cover.
///
/// Points with a zero error (the direct sum) or a zero time are ignored.
pub fn time_at_error(points: &[(f64, f64)], target: f64) -> Option<f64> {
    let mut pts: Vec<(f64, f64)> = points
        .iter()
        .copied()
        .filter(|&(e, t)| e > 0.0 && t > 0.0)
        .collect();
    pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    pts.windows(2)
        .find(|w| w[0].0 <= target && target <= w[1].0)
        .map(|w| {
            let ((e0, t0), (e1, t1)) = (w[0], w[1]);
            if e1 == e0 {
                return t0;
            }
            let f = (target.ln() - e0.ln()) / (e1.ln() - e0.ln());
            (t0.ln() + f * (t1.ln() - t0.ln())).exp()
        })
}

/// The `(error, time)` points of `method` at `n` in `results`.
fn curve(results: &Results, method: &str, n: usize) -> Vec<(f64, f64)> {
    results
        .rows
        .iter()
        .filter(|r| r.method == method && r.n == n)
        .map(|r| (r.rms_error, r.time_ms))
        .collect()
}

fn all_ns(a: &Results, b: &Results) -> BTreeSet<usize> {
    a.rows.iter().chain(&b.rows).map(|r| r.n).collect()
}

/// One method at one N and one target error, in the baseline and in the new run.
#[derive(Debug, PartialEq)]
pub struct ChangeRow {
    pub method: &'static str,
    pub n: usize,
    pub target: f64,
    pub base_ms: Option<f64>,
    pub new_ms: Option<f64>,
}

/// For each approximate method, N and target error: the time to reach that error
/// before and after. Only rows where at least one run reaches the target.
pub fn change_at_equal_error(base: &Results, new: &Results) -> Vec<ChangeRow> {
    let mut out = Vec::new();
    for method in ["bh", "fmm"] {
        for n in all_ns(base, new) {
            for target in TARGET_ERRORS {
                let base_ms = time_at_error(&curve(base, method, n), target);
                let new_ms = time_at_error(&curve(new, method, n), target);
                if base_ms.is_some() || new_ms.is_some() {
                    out.push(ChangeRow {
                        method,
                        n,
                        target,
                        base_ms,
                        new_ms,
                    });
                }
            }
        }
    }
    out
}

/// Barnes-Hut against the FMM at one N and one target error, in a single run.
#[derive(Debug, PartialEq)]
pub struct MethodRow {
    pub n: usize,
    pub target: f64,
    pub bh_ms: Option<f64>,
    pub fmm_ms: Option<f64>,
}

/// For each N and target error: what Barnes-Hut and the FMM cost to reach it.
/// Only rows where at least one of them reaches the target.
pub fn methods_at_equal_error(results: &Results) -> Vec<MethodRow> {
    let mut out = Vec::new();
    for n in all_ns(results, results) {
        for target in TARGET_ERRORS {
            let bh_ms = time_at_error(&curve(results, "bh", n), target);
            let fmm_ms = time_at_error(&curve(results, "fmm", n), target);
            if bh_ms.is_some() || fmm_ms.is_some() {
                out.push(MethodRow {
                    n,
                    target,
                    bh_ms,
                    fmm_ms,
                });
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::results::Row;

    /// Points on the power law `time = 10 * error^-0.5`.
    fn power_law(errors: &[f64]) -> Vec<(f64, f64)> {
        errors.iter().map(|&e| (e, 10.0 * e.powf(-0.5))).collect()
    }

    fn row(method: &str, param: f64, n: usize, time: f64, err: f64) -> Row {
        Row {
            method: method.to_string(),
            param,
            n,
            time_ms: time,
            time_min_ms: time,
            time_max_ms: time,
            rms_error: err,
            max_error: err,
        }
    }

    fn results(rows: Vec<Row>) -> Results {
        Results { meta: vec![], rows }
    }

    #[test]
    fn a_power_law_is_interpolated_exactly() {
        // a straight line on log-log axes, so interpolation loses nothing
        let pts = power_law(&[1e-4, 1e-2, 1.0]);
        let got = time_at_error(&pts, 1e-3).unwrap();
        assert!((got - 10.0 * 1e-3_f64.powf(-0.5)).abs() < 1e-9, "{got}");
    }

    #[test]
    fn a_target_equal_to_a_measured_error_returns_that_time() {
        let pts = vec![(1e-3, 50.0), (1e-2, 8.0), (1e-1, 2.0)];
        assert!((time_at_error(&pts, 1e-2).unwrap() - 8.0).abs() < 1e-9);
        assert!((time_at_error(&pts, 1e-3).unwrap() - 50.0).abs() < 1e-9);
        assert!((time_at_error(&pts, 1e-1).unwrap() - 2.0).abs() < 1e-9);
    }

    #[test]
    fn a_target_outside_the_swept_errors_has_no_answer() {
        let pts = vec![(1e-3, 50.0), (1e-1, 2.0)];
        assert_eq!(time_at_error(&pts, 1e-4), None);
        assert_eq!(time_at_error(&pts, 0.5), None);
    }

    #[test]
    fn a_lower_error_costs_more_time() {
        let pts = vec![(1e-3, 50.0), (1e-2, 8.0), (1e-1, 2.0)];
        let tight = time_at_error(&pts, 2e-3).unwrap();
        let loose = time_at_error(&pts, 5e-2).unwrap();
        assert!(tight > loose);
        assert!(tight < 50.0 && loose > 2.0);
    }

    #[test]
    fn the_order_of_the_points_does_not_matter() {
        let sorted = vec![(1e-3, 50.0), (1e-2, 8.0), (1e-1, 2.0)];
        let shuffled = vec![(1e-1, 2.0), (1e-3, 50.0), (1e-2, 8.0)];
        assert_eq!(time_at_error(&sorted, 4e-3), time_at_error(&shuffled, 4e-3));
    }

    #[test]
    fn zero_error_points_are_ignored() {
        // the direct sum has error 0 and must not break the logarithms
        let mut pts = power_law(&[1e-3, 1e-1]);
        pts.push((0.0, 1000.0));
        let got = time_at_error(&pts, 1e-2).unwrap();
        assert!(got.is_finite() && got > 0.0);
    }

    #[test]
    fn fewer_than_two_points_have_no_answer() {
        assert_eq!(time_at_error(&[], 1e-2), None);
        assert_eq!(time_at_error(&[(1e-2, 5.0)], 1e-2), None);
    }

    #[test]
    fn change_rows_pair_the_baseline_and_new_times() {
        // the new run is exactly twice as fast at every error
        let base = results(vec![
            row("bh", 0.3, 100, 40.0, 1e-3),
            row("bh", 1.0, 100, 4.0, 3e-2),
        ]);
        let new = results(vec![
            row("bh", 0.3, 100, 20.0, 1e-3),
            row("bh", 1.0, 100, 2.0, 3e-2),
        ]);
        let rows = change_at_equal_error(&base, &new);
        assert!(!rows.is_empty());
        for r in &rows {
            assert_eq!(r.method, "bh");
            let (b, n) = (r.base_ms.unwrap(), r.new_ms.unwrap());
            assert!((b / n - 2.0).abs() < 1e-9, "{r:?}");
        }
    }

    #[test]
    fn change_rows_keep_a_target_only_one_run_reaches() {
        let base = results(vec![
            row("fmm", 2.0, 100, 4.0, 3e-2),
            row("fmm", 6.0, 100, 40.0, 3e-3),
        ]);
        // the new run is accurate enough to reach 1e-3 too
        let new = results(vec![
            row("fmm", 2.0, 100, 4.0, 3e-2),
            row("fmm", 8.0, 100, 90.0, 5e-4),
        ]);
        let rows = change_at_equal_error(&base, &new);
        let at = |t: f64| rows.iter().find(|r| r.target == t).unwrap();
        assert!(at(1e-3).base_ms.is_none() && at(1e-3).new_ms.is_some());
    }

    #[test]
    fn change_rows_are_empty_when_no_target_is_reached() {
        let r = results(vec![
            row("bh", 0.5, 100, 4.0, 0.5),
            row("bh", 1.0, 100, 1.0, 0.9),
        ]);
        assert!(change_at_equal_error(&r, &r).is_empty());
    }

    #[test]
    fn methods_are_compared_at_the_same_error() {
        // FMM reaches every error in half the time
        let r = results(vec![
            row("bh", 0.3, 100, 80.0, 1e-3),
            row("bh", 1.0, 100, 8.0, 3e-2),
            row("fmm", 8.0, 100, 40.0, 1e-3),
            row("fmm", 2.0, 100, 4.0, 3e-2),
        ]);
        let rows = methods_at_equal_error(&r);
        assert!(!rows.is_empty());
        for m in &rows {
            let (bh, fmm) = (m.bh_ms.unwrap(), m.fmm_ms.unwrap());
            assert!((bh / fmm - 2.0).abs() < 1e-9, "{m:?}");
        }
    }

    #[test]
    fn direct_rows_do_not_appear_in_the_comparison() {
        let r = results(vec![row("direct", 0.0, 100, 500.0, 0.0)]);
        assert!(methods_at_equal_error(&r).is_empty());
        assert!(change_at_equal_error(&r, &r).is_empty());
    }
}
