//! Reads one or more `bench` CSVs and draws comparison plots as SVG.
//!
//! Usage: `compare [--out plots] results/a.csv results/b.csv ...`
//!
//! Plots written to `--out`:
//! - `time_vs_n_<method>.svg` (bh, fmm): time against N, one line per
//!   (file, parameter), with the direct method for reference.
//! - `error_vs_time_n<N>.svg`: one curve per (file, method), swept over its
//!   parameter, at each N. Lower-left is better.
//!
//! Every plot is log-log. Files are told apart by their commit column.

use plotters::prelude::*;
use std::{collections::BTreeSet, fs};

struct Row {
    commit: String,
    method: String,
    param: f64,
    n: usize,
    time_ms: f64,
    rms_error: f64,
}

struct Series {
    label: String,
    points: Vec<(f64, f64)>,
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

fn read_rows(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    text.lines()
        .skip(1)
        .filter(|l| !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            Row {
                commit: f[0].to_string(),
                method: f[1].to_string(),
                param: f[2].parse().unwrap(),
                n: f[3].parse().unwrap(),
                time_ms: f[4].parse().unwrap(),
                rms_error: f[5].parse().unwrap(),
            }
        })
        .collect()
}

/// Draws `series` on log-log axes into the SVG at `path`.
fn plot(
    path: &str,
    title: &str,
    xlabel: &str,
    ylabel: &str,
    legend: SeriesLabelPosition,
    series: &[Series],
) {
    let all = series.iter().flat_map(|s| s.points.iter());
    let (mut x0, mut x1, mut y0, mut y1) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for &(x, y) in all {
        (x0, x1, y0, y1) = (x0.min(x), x1.max(x), y0.min(y), y1.max(y));
    }
    let root = SVGBackend::new(path, (900, 600)).into_drawing_area();
    root.fill(&WHITE).unwrap();
    let mut chart = ChartBuilder::on(&root)
        .caption(title, ("sans-serif", 24))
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
        .x_desc(xlabel)
        .y_desc(ylabel)
        .draw()
        .unwrap();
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
        .position(legend)
        .draw()
        .unwrap();
    root.present().unwrap();
    println!("wrote {path}");
}

fn main() {
    let mut out = "plots".to_string();
    let mut files: Vec<String> = Vec::new();
    let mut it = std::env::args().skip(1);
    while let Some(a) = it.next() {
        if a == "--out" {
            out = it.next().expect("missing value for --out");
        } else {
            files.push(a);
        }
    }
    assert!(!files.is_empty(), "usage: compare [--out DIR] FILE.csv ...");
    fs::create_dir_all(&out).unwrap();

    let rows: Vec<Row> = files.iter().flat_map(|f| read_rows(f)).collect();
    let commits: Vec<String> = {
        let mut seen = Vec::new();
        for r in &rows {
            if !seen.contains(&r.commit) {
                seen.push(r.commit.clone());
            }
        }
        seen
    };

    // time vs N, one plot per approximate method
    for method in ["bh", "fmm"] {
        let mut series: Vec<Series> = Vec::new();
        for commit in &commits {
            let mut params: Vec<f64> = rows
                .iter()
                .filter(|r| r.commit == *commit && r.method == method)
                .map(|r| r.param)
                .collect();
            params.sort_by(|a, b| a.partial_cmp(b).unwrap());
            params.dedup();
            for p in params {
                let mut points: Vec<(f64, f64)> = rows
                    .iter()
                    .filter(|r| r.commit == *commit && r.method == method && r.param == p)
                    .map(|r| (r.n as f64, r.time_ms))
                    .collect();
                points.sort_by(|a, b| a.partial_cmp(b).unwrap());
                series.push(Series {
                    label: format!("{commit} {method} {p}"),
                    points,
                });
            }
            let mut points: Vec<(f64, f64)> = rows
                .iter()
                .filter(|r| r.commit == *commit && r.method == "direct")
                .map(|r| (r.n as f64, r.time_ms))
                .collect();
            points.sort_by(|a, b| a.partial_cmp(b).unwrap());
            series.push(Series {
                label: format!("{commit} direct"),
                points,
            });
        }
        if series.iter().any(|s| s.points.len() > 0) {
            plot(
                &format!("{out}/time_vs_n_{method}.svg"),
                &format!("Time per step vs N ({method})"),
                "N",
                "time per step (ms)",
                SeriesLabelPosition::UpperLeft,
                &series,
            );
        }
    }

    // error vs time at each N
    let ns: BTreeSet<usize> = rows.iter().map(|r| r.n).collect();
    for n in ns {
        let mut series: Vec<Series> = Vec::new();
        for commit in &commits {
            for method in ["bh", "fmm"] {
                let mut points: Vec<(f64, f64)> = rows
                    .iter()
                    .filter(|r| {
                        r.commit == *commit && r.method == method && r.n == n && r.rms_error > 0.0
                    })
                    .map(|r| (r.time_ms, r.rms_error))
                    .collect();
                points.sort_by(|a, b| a.partial_cmp(b).unwrap());
                if !points.is_empty() {
                    series.push(Series {
                        label: format!("{commit} {method}"),
                        points,
                    });
                }
            }
        }
        if !series.is_empty() {
            plot(
                &format!("{out}/error_vs_time_n{n}.svg"),
                &format!("Accuracy vs cost at N = {n}"),
                "time per step (ms)",
                "RMS relative force error",
                SeriesLabelPosition::UpperRight,
                &series,
            );
        }
    }
}
