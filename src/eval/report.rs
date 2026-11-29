//! Compares a new sweep with a baseline: SVG plots and a printed table.
//!
//! Plots written to the output directory (all log-log):
//! - `speedup_vs_baseline.svg`: baseline time divided by new time for each
//!   configuration, against N. Above 1 the new code is faster. The `direct` line
//!   is a control: the direct sum did not change, so it shows the noise level.
//! - `error_ratio_vs_baseline.svg`: new error divided by baseline error. Above 1
//!   the new code is *less* accurate. Read this next to the speedup, because a
//!   speedup bought with accuracy is not a win.
//! The printed output also has two tables of time at equal error (see
//! [`super::equal_error`]): the new run against the baseline, and Barnes-Hut
//! against the FMM within the new run.
//!
//! - `time_vs_n_bh.svg`, `time_vs_n_fmm.svg`: time against N for both runs.
//! - `error_vs_time_n<N>.svg`: accuracy against cost at each N, both runs.

use super::{
    equal_error::{change_at_equal_error, methods_at_equal_error},
    results::{Results, Row},
};
use plotters::prelude::*;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};

/// A time change smaller than this is called noise even if the ranges of the
/// repeats do not overlap. Running identical code twice back to back on a laptop
/// with the `powersave` governor moved timings by up to about 7%, well outside
/// the run-to-run spread of 3 repeats, because the whole run drifts together.
///
/// Two long sweeps recorded a while apart did much worse: up to about 57%, with
/// the direct-sum control moving the same way. The floor cannot catch that, which
/// is why [`control_drift`] checks the control and warns.
const NOISE_FLOOR: f64 = 0.10;

struct Series {
    label: String,
    points: Vec<(f64, f64)>,
}

struct Spec<'a> {
    path: String,
    title: String,
    xlabel: &'a str,
    ylabel: &'a str,
    legend: SeriesLabelPosition,
    /// A horizontal reference line (and a y range that includes it).
    reference: Option<f64>,
}

const COLORS: [RGBColor; 10] = [
    RGBColor(31, 119, 180),
    RGBColor(255, 127, 14),
    RGBColor(44, 160, 44),
    RGBColor(214, 39, 40),
    RGBColor(148, 103, 189),
    RGBColor(140, 86, 75),
    RGBColor(227, 119, 194),
    RGBColor(127, 127, 127),
    RGBColor(188, 189, 34),
    RGBColor(23, 190, 207),
];

/// Draws `series` on log-log axes.
fn plot(spec: &Spec, series: &[Series]) {
    let (mut x0, mut x1, mut y0, mut y1) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for &(x, y) in series.iter().flat_map(|s| s.points.iter()) {
        (x0, x1, y0, y1) = (x0.min(x), x1.max(x), y0.min(y), y1.max(y));
    }
    if let Some(r) = spec.reference {
        // keep the reference line well inside the frame, and avoid a squashed axis
        y0 = y0.min(r / 1.25);
        y1 = y1.max(r * 1.25);
    }
    let root = SVGBackend::new(&spec.path, (900, 600)).into_drawing_area();
    root.fill(&WHITE).unwrap();
    let mut chart = ChartBuilder::on(&root)
        .caption(&spec.title, ("sans-serif", 24))
        .margin(15)
        .x_label_area_size(45)
        .y_label_area_size(70)
        .build_cartesian_2d(
            (x0 / 1.5..x1 * 1.5).log_scale(),
            (y0 / 1.5..y1 * 1.5).log_scale(),
        )
        .unwrap();
    chart
        .configure_mesh()
        .x_desc(spec.xlabel)
        .y_desc(spec.ylabel)
        .draw()
        .unwrap();
    if let Some(r) = spec.reference {
        chart
            .draw_series(LineSeries::new(
                vec![(x0 / 1.5, r), (x1 * 1.5, r)],
                BLACK.mix(0.6).stroke_width(1),
            ))
            .unwrap();
    }
    for (i, s) in series.iter().enumerate() {
        let color = COLORS[i % COLORS.len()];
        chart
            .draw_series(LineSeries::new(s.points.clone(), color.stroke_width(2)))
            .unwrap()
            .label(&s.label)
            .legend(move |(x, y)| {
                PathElement::new(vec![(x, y), (x + 20, y)], color.stroke_width(2))
            });
        chart
            .draw_series(s.points.iter().map(|&p| Circle::new(p, 3, color.filled())))
            .unwrap();
    }
    chart
        .configure_series_labels()
        .background_style(WHITE.mix(0.8))
        .border_style(BLACK)
        .position(spec.legend.clone())
        .draw()
        .unwrap();
    root.present().unwrap();
    println!("wrote {}", spec.path);
}

/// (method, parameter bits, N) -> row. Parameters are non-negative, so their bit
/// patterns sort like the numbers.
type Key = (String, u64, usize);

fn index(r: &Results) -> BTreeMap<Key, &Row> {
    r.rows
        .iter()
        .map(|row| ((row.method.clone(), row.param.to_bits(), row.n), row))
        .collect()
}

fn sorted(mut points: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    points.sort_by(|a, b| a.partial_cmp(b).unwrap());
    points
}

fn config_label(method: &str, param: f64) -> String {
    match method {
        "direct" => "direct (control)".to_string(),
        _ => format!("{method} {param}"),
    }
}

/// Every header line (other than the commit) on which the two runs differ, as
/// `(key, baseline value, new value)`. A line present in only one run differs.
fn differing_meta(base: &Results, new: &Results) -> Vec<(String, String, String)> {
    let keys: BTreeSet<&str> = base
        .meta
        .iter()
        .chain(&new.meta)
        .map(|(k, _)| k.as_str())
        .filter(|k| *k != "commit")
        .collect();
    keys.into_iter()
        .filter_map(|k| {
            let (a, b) = (
                base.get(k).unwrap_or("(missing)"),
                new.get(k).unwrap_or("(missing)"),
            );
            (a != b).then(|| (k.to_string(), a.to_string(), b.to_string()))
        })
        .collect()
}

/// Prints a warning for every setting or machine detail that differs.
fn warn_if_runs_differ(base: &Results, new: &Results) -> bool {
    let diffs = differing_meta(base, new);
    for (k, a, b) in &diffs {
        eprintln!("warning: {k} differs: baseline `{a}`, new `{b}`");
    }
    if !diffs.is_empty() {
        eprintln!(
            "warning: runs with different settings or on different machines are not comparable"
        );
    }
    !diffs.is_empty()
}

/// The slowest and fastest speedup of the direct sum, which is the control: its
/// code did not change, so any speedup other than 1 is the machine, not the code.
/// `None` if the direct sum is not in both runs.
fn control_drift(base: &Results, new: &Results) -> Option<(f64, f64)> {
    let all = ratios(base, new, speedup);
    let points = all.get(&("direct".to_string(), 0.0_f64.to_bits()))?;
    Some(
        points
            .iter()
            .fold((f64::MAX, f64::MIN), |(lo, hi), &(_, r)| {
                (lo.min(r), hi.max(r))
            }),
    )
}

/// Warns if the control moved by more than [`NOISE_FLOOR`], because then the
/// machine behaved differently in the two runs and smaller changes mean nothing.
fn warn_if_control_moved(base: &Results, new: &Results) -> bool {
    let Some((lo, hi)) = control_drift(base, new) else {
        return false;
    };
    let moved = hi > 1.0 + NOISE_FLOOR || lo < 1.0 / (1.0 + NOISE_FLOOR);
    if moved {
        eprintln!(
            "warning: the direct-sum control did not change, yet its speedup ranged from {lo:.2} to {hi:.2}."
        );
        eprintln!(
            "warning: the machine behaved differently in the two runs (temperature, CPU clock, other load),"
        );
        eprintln!(
            "warning: so treat any change in the tables and plots that is not well beyond that range as noise."
        );
    }
    moved
}

/// Whether the time change from `b` to `n` is real: the ranges of the repeats
/// must not overlap and the change must exceed [`NOISE_FLOOR`].
fn verdict(b: &Row, n: &Row) -> &'static str {
    let ratio = b.time_ms / n.time_ms;
    if n.time_max_ms < b.time_min_ms && ratio > 1.0 + NOISE_FLOOR {
        "faster"
    } else if n.time_min_ms > b.time_max_ms && ratio < 1.0 / (1.0 + NOISE_FLOOR) {
        "slower"
    } else {
        "within noise"
    }
}

/// For each configuration (method, parameter) present in both runs, the points
/// `(N, f(baseline row, new row))`, sorted by N. A row missing from either run,
/// or one where `f` gives `None`, is left out.
fn ratios(
    base: &Results,
    new: &Results,
    f: impl Fn(&Row, &Row) -> Option<f64>,
) -> BTreeMap<(String, u64), Vec<(f64, f64)>> {
    let (bi, ni) = (index(base), index(new));
    let mut out: BTreeMap<(String, u64), Vec<(f64, f64)>> = BTreeMap::new();
    for (key, b) in &bi {
        let Some(n) = ni.get(key) else { continue };
        if let Some(y) = f(b, n) {
            out.entry((key.0.clone(), key.1))
                .or_default()
                .push((b.n as f64, y));
        }
    }
    out.values_mut()
        .for_each(|v| v.sort_by(|a, b| a.partial_cmp(b).unwrap()));
    out
}

/// The speedup of `n` over `b`: above 1 is faster.
fn speedup(b: &Row, n: &Row) -> Option<f64> {
    Some(b.time_ms / n.time_ms)
}

/// The error of `n` relative to `b`: above 1 is less accurate. Not defined when
/// either error is zero (the direct sum).
fn error_ratio(b: &Row, n: &Row) -> Option<f64> {
    (b.rms_error > 0.0 && n.rms_error > 0.0).then(|| n.rms_error / b.rms_error)
}

/// Prints one line per configuration: times, speedup, error change, and whether
/// the time change is larger than the run-to-run spread.
fn print_summary(base: &Results, new: &Results) {
    let (bi, ni) = (index(base), index(new));
    println!("\nbaseline {} -> new {}\n", base.commit(), new.commit());
    println!(
        "{:<7} {:>5} {:>8} {:>11} {:>11} {:>8} {:>8}  {}",
        "method", "param", "n", "base ms", "new ms", "speedup", "error x", "time change"
    );
    for (key, b) in &bi {
        let Some(n) = ni.get(key) else { continue };
        let ratio = b.time_ms / n.time_ms;
        let verdict = verdict(b, n);
        let err = if b.rms_error > 0.0 && n.rms_error > 0.0 {
            format!("{:.2}", n.rms_error / b.rms_error)
        } else {
            "-".to_string()
        };
        println!(
            "{:<7} {:>5} {:>8} {:>11.1} {:>11.1} {:>8.2} {:>8}  {}",
            b.method, b.param, b.n, b.time_ms, n.time_ms, ratio, err, verdict
        );
    }
    println!(
        "\n`speedup` > 1 means the new code is faster; `error x` > 1 means it is less accurate."
    );
    println!(
        "`faster`/`slower` need the repeats' ranges to not overlap AND a change of over {:.0}%;",
        NOISE_FLOOR * 100.0
    );
    println!(
        "anything else is `within noise`. The `direct` line is a control: it did not change.\n"
    );
}

fn ms_or_dash(t: Option<f64>) -> String {
    t.map_or("-".to_string(), |t| format!("{t:.1}"))
}

/// Prints the time each method needs to reach fixed errors, before and after,
/// and Barnes-Hut against the FMM in the new run.
fn print_equal_error(base: &Results, new: &Results) {
    println!("Time per step at equal error (log-log interpolation between the swept settings;");
    println!("rows are left out where neither run's sweep reaches the target)\n");
    println!(
        "{:<7} {:>8} {:>9} {:>11} {:>11} {:>8}",
        "method", "n", "error", "base ms", "new ms", "speedup"
    );
    for r in change_at_equal_error(base, new) {
        let speedup = match (r.base_ms, r.new_ms) {
            (Some(b), Some(n)) => format!("{:.2}", b / n),
            _ => "-".to_string(),
        };
        println!(
            "{:<7} {:>8} {:>9.0e} {:>11} {:>11} {:>8}",
            r.method,
            r.n,
            r.target,
            ms_or_dash(r.base_ms),
            ms_or_dash(r.new_ms),
            speedup
        );
    }
    println!("\nBarnes-Hut against the FMM at equal error, new run:\n");
    println!(
        "{:>8} {:>9} {:>11} {:>11} {:>12}",
        "n", "error", "bh ms", "fmm ms", "bh / fmm"
    );
    for m in methods_at_equal_error(new) {
        let ratio = match (m.bh_ms, m.fmm_ms) {
            (Some(b), Some(f)) => format!("{:.2}", b / f),
            _ => "-".to_string(),
        };
        println!(
            "{:>8} {:>9.0e} {:>11} {:>11} {:>12}",
            m.n,
            m.target,
            ms_or_dash(m.bh_ms),
            ms_or_dash(m.fmm_ms),
            ratio
        );
    }
    println!("\n`bh / fmm` above 1 means the FMM reaches that error faster.\n");
}

/// Compares `new` against `base`: prints the table and writes the plots to `out`.
pub fn compare(base: &Results, new: &Results, out: &str) -> Result<(), String> {
    fs::create_dir_all(out).map_err(|e| format!("cannot create {out}: {e}"))?;
    let runs_differ = warn_if_runs_differ(base, new);
    let control_moved = warn_if_control_moved(base, new);
    print_summary(base, new);
    print_equal_error(base, new);
    let caveat = if runs_differ {
        " (runs differ!)"
    } else if control_moved {
        " (timing drift!)"
    } else {
        ""
    };

    let speedup_map = ratios(base, new, speedup);
    let error_ratio_map = ratios(base, new, error_ratio);
    let to_series = |m: BTreeMap<(String, u64), Vec<(f64, f64)>>| -> Vec<Series> {
        m.into_iter()
            .map(|((method, bits), pts)| Series {
                label: config_label(&method, f64::from_bits(bits)),
                points: pts,
            })
            .collect()
    };
    let (speedup, error_ratio) = (to_series(speedup_map), to_series(error_ratio_map));
    if !speedup.is_empty() {
        plot(
            &Spec {
                path: format!("{out}/speedup_vs_baseline.svg"),
                title: format!("Speedup over baseline{caveat}"),
                xlabel: "N",
                ylabel: "baseline time / new time",
                legend: SeriesLabelPosition::UpperLeft,
                reference: Some(1.0),
            },
            &speedup,
        );
    }
    if !error_ratio.is_empty() {
        plot(
            &Spec {
                path: format!("{out}/error_ratio_vs_baseline.svg"),
                title: "Error relative to baseline (above 1 is worse)".to_string(),
                xlabel: "N",
                ylabel: "new error / baseline error",
                legend: SeriesLabelPosition::UpperLeft,
                reference: Some(1.0),
            },
            &error_ratio,
        );
    }

    // both runs on the same axes
    let runs: [(&str, &Results); 2] = [("baseline", base), ("new", new)];
    let label = |role: &str, r: &Results| format!("{role} ({})", r.commit());

    for method in ["bh", "fmm"] {
        let mut series: Vec<Series> = Vec::new();
        for (role, r) in runs {
            let params: BTreeSet<u64> = r
                .rows
                .iter()
                .filter(|x| x.method == method)
                .map(|x| x.param.to_bits())
                .collect();
            for bits in params {
                let points = r
                    .rows
                    .iter()
                    .filter(|x| x.method == method && x.param.to_bits() == bits)
                    .map(|x| (x.n as f64, x.time_ms))
                    .collect();
                series.push(Series {
                    label: format!("{} {method} {}", label(role, r), f64::from_bits(bits)),
                    points: sorted(points),
                });
            }
            let points = r
                .rows
                .iter()
                .filter(|x| x.method == "direct")
                .map(|x| (x.n as f64, x.time_ms))
                .collect();
            series.push(Series {
                label: format!("{} direct", label(role, r)),
                points: sorted(points),
            });
        }
        if series.iter().any(|s| !s.points.is_empty()) {
            plot(
                &Spec {
                    path: format!("{out}/time_vs_n_{method}.svg"),
                    title: format!("Time per step vs N ({method}){caveat}"),
                    xlabel: "N",
                    ylabel: "time per step (ms)",
                    legend: SeriesLabelPosition::UpperLeft,
                    reference: None,
                },
                &series,
            );
        }
    }

    let ns: BTreeSet<usize> = runs
        .iter()
        .flat_map(|(_, r)| r.rows.iter().map(|x| x.n))
        .collect();
    for n in ns {
        let mut series: Vec<Series> = Vec::new();
        for (role, r) in runs {
            for method in ["bh", "fmm"] {
                let points: Vec<(f64, f64)> = r
                    .rows
                    .iter()
                    .filter(|x| x.method == method && x.n == n && x.rms_error > 0.0)
                    .map(|x| (x.time_ms, x.rms_error))
                    .collect();
                if !points.is_empty() {
                    series.push(Series {
                        label: format!("{} {method}", label(role, r)),
                        points: sorted(points),
                    });
                }
            }
        }
        if !series.is_empty() {
            plot(
                &Spec {
                    path: format!("{out}/error_vs_time_n{n}.svg"),
                    title: format!("Accuracy vs cost at N = {n}{caveat}"),
                    xlabel: "time per step (ms)",
                    ylabel: "RMS relative force error",
                    legend: SeriesLabelPosition::UpperRight,
                    reference: None,
                },
                &series,
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(method: &str, param: f64, n: usize, time: f64, spread: f64, err: f64) -> Row {
        Row {
            method: method.to_string(),
            param,
            n,
            time_ms: time,
            time_min_ms: time * (1.0 - spread),
            time_max_ms: time * (1.0 + spread),
            rms_error: err,
            max_error: err * 10.0,
        }
    }

    fn results(meta: &[(&str, &str)], rows: Vec<Row>) -> Results {
        Results {
            meta: meta
                .iter()
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect(),
            rows,
        }
    }

    // ---- verdict

    #[test]
    fn a_large_change_with_separate_ranges_is_real() {
        let b = row("bh", 0.5, 100, 100.0, 0.02, 1e-3);
        let faster = row("bh", 0.5, 100, 50.0, 0.02, 1e-3);
        let slower = row("bh", 0.5, 100, 200.0, 0.02, 1e-3);
        assert_eq!(verdict(&b, &faster), "faster");
        assert_eq!(verdict(&b, &slower), "slower");
    }

    #[test]
    fn a_change_under_the_noise_floor_is_noise_even_with_tight_ranges() {
        // 5% apart with 1% spread: the ranges do not overlap, but it is under 10%
        let b = row("bh", 0.5, 100, 100.0, 0.01, 1e-3);
        let n = row("bh", 0.5, 100, 95.0, 0.01, 1e-3);
        assert_eq!(verdict(&b, &n), "within noise");
    }

    #[test]
    fn a_large_change_with_overlapping_ranges_is_noise() {
        // 30% apart but each run's repeats span 40%, so they overlap
        let b = row("bh", 0.5, 100, 100.0, 0.4, 1e-3);
        let n = row("bh", 0.5, 100, 70.0, 0.4, 1e-3);
        assert_eq!(verdict(&b, &n), "within noise");
    }

    #[test]
    fn identical_runs_are_noise() {
        let b = row("fmm", 4.0, 100, 10.0, 0.0, 1e-3);
        assert_eq!(verdict(&b, &b), "within noise");
    }

    // ---- the control

    fn control_runs(ratios: &[(usize, f64)]) -> (Results, Results) {
        let base = results(
            &[],
            ratios
                .iter()
                .map(|&(n, _)| row("direct", 0.0, n, 100.0, 0.0, 0.0))
                .collect(),
        );
        let new = results(
            &[],
            ratios
                .iter()
                .map(|&(n, r)| row("direct", 0.0, n, 100.0 / r, 0.0, 0.0))
                .collect(),
        );
        (base, new)
    }

    #[test]
    fn the_control_drift_is_its_slowest_and_fastest_speedup() {
        let (base, new) = control_runs(&[(100, 1.5), (1000, 1.0), (10000, 0.8)]);
        let (lo, hi) = control_drift(&base, &new).unwrap();
        assert!(
            (lo - 0.8).abs() < 1e-12 && (hi - 1.5).abs() < 1e-12,
            "{lo} {hi}"
        );
    }

    #[test]
    fn a_control_that_moved_past_the_noise_floor_triggers_the_warning() {
        let (base, new) = control_runs(&[(100, 1.4), (1000, 1.0)]);
        assert!(warn_if_control_moved(&base, &new));
        let (base, new) = control_runs(&[(100, 0.8), (1000, 1.0)]);
        assert!(
            warn_if_control_moved(&base, &new),
            "slower must trigger too"
        );
    }

    #[test]
    fn a_steady_control_does_not_trigger_the_warning() {
        let (base, new) = control_runs(&[(100, 1.05), (1000, 0.97), (10000, 1.0)]);
        assert!(!warn_if_control_moved(&base, &new));
    }

    #[test]
    fn no_direct_rows_means_no_control_and_no_warning() {
        let r = results(&[], vec![row("bh", 0.5, 100, 1.0, 0.0, 1e-3)]);
        assert_eq!(control_drift(&r, &r), None);
        assert!(!warn_if_control_moved(&r, &r));
    }

    // ---- header differences

    #[test]
    fn identical_headers_do_not_differ_even_with_different_commits() {
        let a = results(&[("commit", "aaa"), ("cpu", "X"), ("steps", "3")], vec![]);
        let b = results(&[("commit", "bbb"), ("cpu", "X"), ("steps", "3")], vec![]);
        assert!(differing_meta(&a, &b).is_empty());
    }

    #[test]
    fn a_different_value_is_reported_with_both_sides() {
        let a = results(&[("cpu", "X"), ("steps", "3")], vec![]);
        let b = results(&[("cpu", "Y"), ("steps", "3")], vec![]);
        assert_eq!(
            differing_meta(&a, &b),
            vec![("cpu".to_string(), "X".to_string(), "Y".to_string())]
        );
    }

    #[test]
    fn a_line_missing_from_either_side_is_a_difference() {
        // e.g. a baseline recorded before `steps` was written
        let old = results(&[("cpu", "X")], vec![]);
        let new = results(&[("cpu", "X"), ("steps", "3")], vec![]);
        let expected = vec![(
            "steps".to_string(),
            "(missing)".to_string(),
            "3".to_string(),
        )];
        assert_eq!(differing_meta(&old, &new), expected);
        let expected = vec![(
            "steps".to_string(),
            "3".to_string(),
            "(missing)".to_string(),
        )];
        assert_eq!(differing_meta(&new, &old), expected);
    }

    // ---- matching configurations

    fn sample_runs() -> (Results, Results) {
        let base = results(
            &[],
            vec![
                row("direct", 0.0, 100, 10.0, 0.0, 0.0),
                row("bh", 0.5, 100, 8.0, 0.0, 1e-3),
                row("bh", 0.5, 200, 20.0, 0.0, 1e-3),
                row("bh", 0.9, 100, 4.0, 0.0, 1e-2), // not in the new run
            ],
        );
        let new = results(
            &[],
            vec![
                row("direct", 0.0, 100, 10.0, 0.0, 0.0),
                row("bh", 0.5, 200, 10.0, 0.0, 2e-3), // listed first, out of order
                row("bh", 0.5, 100, 4.0, 0.0, 2e-3),
                row("fmm", 4.0, 100, 1.0, 0.0, 1e-3), // not in the baseline
            ],
        );
        (base, new)
    }

    #[test]
    fn speedups_are_matched_by_configuration_and_sorted_by_n() {
        let (base, new) = sample_runs();
        let s = ratios(&base, &new, speedup);
        let bh = &s[&("bh".to_string(), 0.5_f64.to_bits())];
        assert_eq!(bh, &vec![(100.0, 2.0), (200.0, 2.0)]);
        let direct = &s[&("direct".to_string(), 0.0_f64.to_bits())];
        assert_eq!(direct, &vec![(100.0, 1.0)]);
    }

    #[test]
    fn configurations_in_only_one_run_are_left_out() {
        let (base, new) = sample_runs();
        let s = ratios(&base, &new, speedup);
        assert!(!s.contains_key(&("fmm".to_string(), 4.0_f64.to_bits())));
        assert!(!s.contains_key(&("bh".to_string(), 0.9_f64.to_bits())));
        assert_eq!(s.len(), 2);
    }

    #[test]
    fn error_ratios_are_new_over_baseline_and_skip_the_direct_sum() {
        let (base, new) = sample_runs();
        let e = ratios(&base, &new, error_ratio);
        let bh = &e[&("bh".to_string(), 0.5_f64.to_bits())];
        assert!(bh.iter().all(|&(_, r)| (r - 2.0).abs() < 1e-12));
        assert!(!e.contains_key(&("direct".to_string(), 0.0_f64.to_bits())));
    }

    #[test]
    fn a_run_compared_with_itself_has_unit_ratios() {
        let (base, _) = sample_runs();
        for map in [
            ratios(&base, &base, speedup),
            ratios(&base, &base, error_ratio),
        ] {
            assert!(map.values().flatten().all(|&(_, r)| r == 1.0));
        }
    }

    // ---- the whole comparison

    #[test]
    fn comparing_two_runs_writes_every_plot() {
        let dir = std::env::temp_dir().join(format!("bnb-report-test-{}", std::process::id()));
        let out = dir.to_str().unwrap();
        let mut rows = Vec::new();
        for (n, scale) in [(100, 1.0), (1000, 12.0)] {
            rows.push(row("direct", 0.0, n, 10.0 * scale, 0.01, 0.0));
            for (p, t, e) in [(0.3, 8.0, 1e-3), (0.9, 2.0, 2e-2)] {
                rows.push(row("bh", p, n, t * scale, 0.01, e));
            }
            for (p, t, e) in [(2.0, 1.0, 2e-2), (6.0, 6.0, 8e-4)] {
                rows.push(row("fmm", p, n, t * scale, 0.01, e));
            }
        }
        let base = results(&[("commit", "old")], rows.clone());
        let new = results(&[("commit", "new")], rows);
        let result = compare(&base, &new, out);
        let files: Vec<String> = std::fs::read_dir(&dir)
            .map(|d| {
                d.filter_map(|f| f.ok()?.file_name().into_string().ok())
                    .collect()
            })
            .unwrap_or_default();
        let _ = std::fs::remove_dir_all(&dir);
        result.unwrap();
        for expected in [
            "speedup_vs_baseline.svg",
            "error_ratio_vs_baseline.svg",
            "time_vs_n_bh.svg",
            "time_vs_n_fmm.svg",
            "error_vs_time_n100.svg",
            "error_vs_time_n1000.svg",
        ] {
            assert!(
                files.iter().any(|f| f == expected),
                "missing {expected} in {files:?}"
            );
        }
    }

    #[test]
    fn comparing_runs_with_nothing_in_common_does_not_fail() {
        let dir = std::env::temp_dir().join(format!("bnb-report-empty-{}", std::process::id()));
        let base = results(&[], vec![row("bh", 0.5, 100, 1.0, 0.0, 1e-3)]);
        let new = results(&[], vec![row("fmm", 4.0, 999, 1.0, 0.0, 1e-3)]);
        let result = compare(&base, &new, dir.to_str().unwrap());
        let _ = std::fs::remove_dir_all(&dir);
        assert!(result.is_ok());
    }
}
