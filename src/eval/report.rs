//! Compares a new sweep with a baseline: SVG plots and a printed table.
//!
//! Plots written to the output directory (all log-log):
//! - `speedup_vs_baseline.svg`: baseline time divided by new time for each
//!   configuration, against N. Above 1 the new code is faster. The `direct` line
//!   is a control: the direct sum did not change, so it shows the noise level.
//! - `error_ratio_vs_baseline.svg`: new error divided by baseline error. Above 1
//!   the new code is *less* accurate. Read this next to the speedup, because a
//!   speedup bought with accuracy is not a win.
//! - `time_vs_n_bh.svg`, `time_vs_n_fmm.svg`: time against N for both runs.
//! - `error_vs_time_n<N>.svg`: accuracy against cost at each N, both runs.

use super::results::{Results, Row};
use plotters::prelude::*;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};

/// A time change smaller than this is called noise even if the ranges of the
/// repeats do not overlap. Running identical code twice on a laptop with the
/// `powersave` governor moved timings by up to about 7%, well outside the
/// run-to-run spread of 3 repeats, because the whole run drifts together.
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

/// Prints a warning for every header line (other than the commit) that differs.
fn warn_if_machines_differ(base: &Results, new: &Results) -> bool {
    let mut differs = false;
    for (k, v) in &base.meta {
        if k == "commit" {
            continue;
        }
        let other = new.get(k).unwrap_or("(missing)");
        if v != other {
            eprintln!("warning: {k} differs: baseline `{v}`, new `{other}`");
            differs = true;
        }
    }
    if differs {
        eprintln!("warning: timings from different machines or builds are not comparable");
    }
    differs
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
        let verdict = if n.time_max_ms < b.time_min_ms && ratio > 1.0 + NOISE_FLOOR {
            "faster"
        } else if n.time_min_ms > b.time_max_ms && ratio < 1.0 / (1.0 + NOISE_FLOOR) {
            "slower"
        } else {
            "within noise"
        };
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

/// Compares `new` against `base`: prints the table and writes the plots to `out`.
pub fn compare(base: &Results, new: &Results, out: &str) -> Result<(), String> {
    fs::create_dir_all(out).map_err(|e| format!("cannot create {out}: {e}"))?;
    let machines_differ = warn_if_machines_differ(base, new);
    print_summary(base, new);
    let caveat = if machines_differ {
        " (machines differ!)"
    } else {
        ""
    };
    let (bi, ni) = (index(base), index(new));

    // speedup and error ratio, matched by configuration
    let mut speedup: BTreeMap<(String, u64), Vec<(f64, f64)>> = BTreeMap::new();
    let mut error_ratio: BTreeMap<(String, u64), Vec<(f64, f64)>> = BTreeMap::new();
    for (key, b) in &bi {
        let Some(n) = ni.get(key) else { continue };
        let id = (key.0.clone(), key.1);
        speedup
            .entry(id.clone())
            .or_default()
            .push((b.n as f64, b.time_ms / n.time_ms));
        if b.rms_error > 0.0 && n.rms_error > 0.0 {
            error_ratio
                .entry(id)
                .or_default()
                .push((b.n as f64, n.rms_error / b.rms_error));
        }
    }
    let to_series = |m: BTreeMap<(String, u64), Vec<(f64, f64)>>| -> Vec<Series> {
        m.into_iter()
            .map(|((method, bits), pts)| Series {
                label: config_label(&method, f64::from_bits(bits)),
                points: sorted(pts),
            })
            .collect()
    };
    let (speedup, error_ratio) = (to_series(speedup), to_series(error_ratio));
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
