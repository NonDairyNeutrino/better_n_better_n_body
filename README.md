# better-n-better-n-body

A showcase of better and better algorithms for simulating gravitational N-body systems, written in Rust. Each algorithm trades a little accuracy for a lot of speed, and the code is meant to be read in order, from the simplest to the most sophisticated.

## Algorithms

| Algorithm      | Cost per step | Status  |
| -------------- | ------------- | ------- |
| Direct         | O(N²)         | Done    |
| Barnes-Hut     | O(N log N)    | Done    |
| Fast Multipole | O(N)          | Done    |

### Direct
Sums the pull of every body on every other body. It is exact (up to the integrator) and serves as the reference the other methods are checked against. See `src/direct.rs`.

### Barnes-Hut
Builds an octree over the bodies each step. A distant cell is treated as a single point mass at its center of mass, so the force on a body needs only about log N interactions instead of N. See `src/barnes_hut.rs` and `src/barnes_hut/tree.rs`.

The accuracy knob is the opening angle θ (called `resolution` in the code). A cell is treated as one point mass when `cell width < θ × distance to its center of mass`. At θ = 0 no cell is ever approximated, so the result matches direct summation. Larger θ is faster and less accurate.

### Fast Multipole Method
Barnes-Hut still makes every body consult the far cells one by one, and bodies that sit next to each other repeat nearly the same consultations. The FMM does that work once per cell. Each cell builds the smooth field that all the distant masses create over it, and every body in the cell reads its acceleration from that field. Near neighbours are still summed directly. The work per body stops growing with N, so the cost is O(N).

Each time step has four stages:

1. Build the tree (a cell is split while it holds more than 64 bodies).
2. Up: describe every cell's mass from afar (P2M at the leaves, M2M up the tree).
3. Across: one traversal of the tree. Cells that are far enough apart convert their description into a field over the other cell (M2L), and near leaves sum their bodies directly (P2P).
4. Down: each cell passes its field to its children (L2L), and each body reads its acceleration from its leaf's field (L2P).

The accuracy knob is the expansion order `p` (the `order` argument of `fmm::simulate`). A higher order is slower and more accurate. Two constants in `src/fmm/tree.rs` also matter: `MAX_LEAF_BODIES` (64) and `SEPARATION` (1.5, how wide the gap between two cells must be, in units of the sum of their half-widths, for the far-field conversion to be used; 1.0 would mean "not adjacent"). Cells that touch are always summed directly, and a looser rule converts more pairs but needs a higher order to reach the same accuracy.

See `src/fmm.rs` and `src/fmm/`. For the idea in everyday terms see `src/fmm/README.md`, and for the physics in words, with no equations, see `src/fmm/PHYSICS.md` and `PHYSICS.md`.

## Running

```sh
cargo run --release                        # sweep every method, save the run, compare with the baseline
cargo run --release -- --set-baseline      # sweep and save the run as the new baseline
cargo test                                 # unit tests, FMM and Barnes-Hut accuracy against direct summation
```

Use `--release`: debug builds are far too slow to say anything meaningful about performance.

### Measuring a change

The default command is the whole analysis. It runs every method for 3 time steps (`--steps`) over a range of N and parameters (`--ns`, `--thetas`, `--orders`), repeats each run 3 times (`--repeats`) and reports the median time **per step**, so tree rebuilds and the motion of the bodies are part of what is timed. It measures each method's error against a **full direct sum over every body**, run for the same steps, and saves everything as `results/<commit>.csv`. The error is measured on the mean acceleration over the run, so with one step it is exactly the force error and with more it also includes how far the trajectories drift apart. Direct summation at N = 100,000 dominates the runtime: the default sweep does about 13 minutes of timed work in total. Use `--steps 1 --repeats 1` for a quick look.

The saved file records the commit (with `-dirty` if the tree had uncommitted changes), the settings (steps, repeats, `dt`, seed) and the machine: CPU, cores, memory, CPU governor, OS and build profile. Results with different settings, or from different machines or builds, are not comparable, and the comparison warns if any of these differ. Note the governor: `powersave` lets the clock drift, which adds noise.

The **baseline** is the saved "before": `results/baseline.csv`, the measurements of the code as it stood before the change you are testing. The workflow is:

1. On the unchanged code, run `cargo run --release -- --set-baseline`.
2. Make your change and run `cargo run --release`. It prints a table and writes plots to `plots/`.
3. If you keep the change, run `--set-baseline` again so the next change is measured against it.

Only `results/baseline.csv` is tracked in git; the per-commit files are local. To compare saved files without re-running the sweep:

```sh
cargo run --release --bin compare -- results/abc1234.csv                 # against results/baseline.csv
cargo run --release --bin compare -- results/old.csv results/new.csv     # two named files
```

Plots in `plots/` (all log-log):

- `speedup_vs_baseline.svg`: baseline time divided by new time, per configuration. Above 1 is faster. The `direct` line is a control: that code did not change, so how far it strays from 1 is the noise.
- `error_ratio_vs_baseline.svg`: new error divided by baseline error. Above 1 is **less accurate**. Read it next to the speedup, because a speedup bought with accuracy is not a win.
- `error_vs_time_n<N>.svg`: accuracy against cost for both runs. At the same error, the lower curve is the faster method.
- `time_vs_n_bh.svg`, `time_vs_n_fmm.svg`: time against N for both runs.

`compare` also prints **time at equal error**, which is the fair way to compare. Settings are not comparable (θ = 0.5 and order 4 are not equally accurate), so for fixed RMS errors (1×10⁻², 3×10⁻³, 1×10⁻³) it reads off what each method costs to reach that error, by interpolating between the swept settings on log-log axes. It is printed twice: the new run against the baseline, where a change that trades accuracy for speed no longer looks like a win, and Barnes-Hut against the FMM within the new run. The answer is approximate and never extrapolated, so a target outside the swept errors is left out.

The table that `compare` prints marks a change as `faster` or `slower` only if the fastest-to-slowest ranges of the repeats do not overlap **and** the change exceeds 10%. Running identical code twice on one laptop moved timings by up to about 7%, so anything smaller is called noise.

The other binaries run one thing once: `direct`, `bh --theta 0.5` and `fmm --order 4` (all take `--n`, `--seed`, `--dt` and `--total-time`; `n` defaults to 100000), and `bench` runs the sweep without comparing.

### Profiling

Because each method is its own binary, a profile shows only that method. Use [`cargo flamegraph`](https://github.com/flamegraph-rs/flamegraph) (`cargo install flamegraph`; it needs `perf` on Linux):

```sh
CARGO_PROFILE_RELEASE_DEBUG=true cargo flamegraph --bin fmm -o fmm.svg -- --order 4 --n 100000
```

Everything after `--` goes to the program, so the options are the same as for running it directly. Open `fmm.svg` in a browser: wider boxes are where more time is spent, and you can click a box to zoom in. The environment variable adds debug symbols to the release build so the boxes carry function names. It does not change the optimizations, but it does rebuild, so the first run is slow. Swap `--bin fmm` for `--bin bh` or `--bin direct` to profile the others.

Two things to know. `perf` writes a large `perf.data` file (hundreds of MB at N = 100,000) into the current directory, which is git-ignored and safe to delete. And the generated bodies are part of the run, so for short profiles use a larger `--n` or more steps (`--total-time`) so the simulation dominates over setup. The compiler inlines small functions into their callers, so the operators (`p2p`, `m2l` and so on) may appear merged into the traversal that calls them.

### With Docker

Each [release](https://github.com/NonDairyNeutrino/better_n_better_n_body/releases) publishes a container image, so you can run the sweep without installing Rust:

```sh
docker run --rm ghcr.io/nondairyneutrino/better_n_better_n_body
```

This runs `bench` with its defaults and prints progress to stderr. The CSV is written inside the container, so mount a directory to keep it: `-v "$PWD/results:/results" ... --out /results`. The other binaries are in the image too: `docker run --rm --entrypoint fmm ghcr.io/nondairyneutrino/better_n_better_n_body --order 4`. To pin a version, use a tag such as `ghcr.io/nondairyneutrino/better_n_better_n_body:0.1.0`. The image is built for `linux/amd64` only.

To build the image yourself:

```sh
docker build -t better-n-better-n-body .
docker run --rm better-n-better-n-body
```

## Benchmarks

The baseline sweep (`results/baseline.csv`): uniform random bodies, a run of 3 time steps (`dt` = 0.1), release build, median of 3 runs (including direct summation), one machine (an 8-thread laptop CPU with the `powersave` governor). The times are per step. The error is measured against direct summation over every body, for the same 3 steps. "RMS error" is the root-mean-square error in the mean acceleration relative to the root-mean-square acceleration; "worst-body error" is the largest relative error on any single body. At 100,000 bodies:

| Method | Time per step | Speedup vs. direct | RMS error | Worst-body error |
| ------ | ------------- | ------------------ | --------- | ---------------- |
| Direct | 42.7 s | 1× | 0 | 0 |
| Barnes-Hut, θ = 0.3 | 12.3 s | 3× | 9.8×10⁻⁴ | 1.9×10⁻¹ |
| Barnes-Hut, θ = 0.5 | 3.6 s | 12× | 3.5×10⁻³ | 7.8×10⁻² |
| Barnes-Hut, θ = 0.7 | 1.7 s | 26× | 8.0×10⁻³ | 2.0×10⁻¹ |
| Barnes-Hut, θ = 1 | 849 ms | 50× | 2.1×10⁻² | 5.5×10⁻¹ |
| FMM, order 2 | 543 ms | 79× | 2.2×10⁻² | 1.6×10⁰ |
| FMM, order 4 | 2.0 s | 21× | 2.7×10⁻³ | 5.1×10⁻² |
| FMM, order 6 | 6.1 s | 7× | 9.1×10⁻⁴ | 2.5×10⁻² |
| FMM, order 8 | 15.1 s | 3× | 3.5×10⁻⁴ | 1.6×10⁻² |

Compare methods at equal error, not at equal settings. Here are the times to reach fixed errors, read off the sweep by `compare`:

| N | Error | Barnes-Hut | FMM | FMM advantage |
| - | ----- | ---------- | --- | ------------- |
| 10,000 | 1.0×10⁻² | 96 ms | 94 ms | 1.02× |
| 10,000 | 3.0×10⁻³ | 261 ms | 209 ms | 1.25× |
| 10,000 | 1.0×10⁻³ | not reached | 608 ms | - |
| 100,000 | 1.0×10⁻² | 1.4 s | 875 ms | 1.63× |
| 100,000 | 3.0×10⁻³ | 4.2 s | 1.9 s | 2.24× |
| 100,000 | 1.0×10⁻³ | 12.1 s | 5.5 s | 2.20× |

At the coarsest setting the two methods are close (θ = 1.0 and order 2 both give about 2×10⁻² in about 0.5–0.85 s). The FMM's lead grows as the target error tightens and as N grows: at 100,000 bodies it needs about 60% of Barnes-Hut's time at 10⁻² error and less than half at 3×10⁻³, while at 10,000 bodies the two are nearly tied at 10⁻². The RMS error hides outliers: at order 2 the worst body is off by more than 100%.

Things to keep in mind:

- **Small N is dominated by close encounters, not by the method.** At N = 1000 every setting has an RMS error of at least 6×10⁻², and the error stalls instead of shrinking steadily as θ falls or the order rises (orders 4 and 6 are nearly identical), so no target is reached and the equal-error rows are left out. With so few random bodies some pair always starts very close, and a force difference in step 1 changes that pair's step-2 force enormously. At N ≥ 10,000 the errors are back in the single-step range. Use `--steps 1` to see the pure force error at every N.
- **Uniform random bodies are the easy case for an octree.** Clustered inputs may move the crossover; see [#12](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/12).
- **Noise.** Treat differences smaller than about 10% as ties. Run `cargo run --release` on your own machine for numbers you can trust; the time-against-N plots show how each method scales.
- **Old numbers.** Earlier versions of this README showed the FMM at order 2 taking 3.4 s with an error of 6×10⁻³ for one force evaluation. The FMM has been optimized since, and the separation rule has changed (`SEPARATION`, commit `f10c49d`), so those FMM rows are no longer comparable.

## Roadmap

Planned work on the Fast Multipole Method, in the order it is intended to be done. Each item is tracked as a GitHub issue. At order 2 (profiled after #1) the FMM's time splits roughly as 40% for the M2L conversions, which include building their tables, 34% for the near field (P2P), and 9% in `harmonics` itself, so the remaining items go after those three.

| # | Item | Why | Notes |
| - | ---- | --- | ----- |
| [#1](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/1) | Fuse and scale the M2L table without `powi` or `isqrt` | about 13% of the time is spent in `powi` and integer square roots when building each table | done: measured about 5–6% faster (estimate was 12–14%); `powi` and `isqrt` are gone from the M2L path |
| [#2](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/2) | Precompute the recurrence coefficients in `harmonics` | two square roots and a division per entry depend only on `(n, m)` | after 1 |
| [#3](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/3) | Cache M2L tables by level and relative offset | about a thousand offsets recur for 3.8 million conversions | after 1 and 2; floating-point keys need rounding |
| [#4](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/4) | Evaluate the gradient directly in L2P | O(p²) per body instead of an O(p⁴) shift followed by reading degree 1 | independent of the others; derivative factors must be checked numerically first |
| [#5](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/5) | Upgrade M2L to O(p²) per interaction (plane-wave expansions) | diagonal translation operators; an FFT is used for the azimuthal part | needs the standard directional interaction lists; likely pays off only from order 6 or so |
| [#6](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/6) | Speed up P2P | `powi`, a self-check branch per pair, and each pair done twice | Newton's third law, a direct `1/r³`, contiguous arrays |
| [#7](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/7) | Reduce the number of M2L conversions per cell | about a thousand per cell now, against at most 189 for the standard interaction list | trades accuracy; the end-to-end error bounds guard it |
| [#8](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/8) | Reuse buffers, then an arena / struct-of-arrays layout | allocation, cache behaviour, parallelism | a large rewrite, deliberately later |
| [#9](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/9) | Re-tune the leaf limit and θ; report error next to time in the benchmark | the best leaf size moves whenever the near or far field gets cheaper | the benchmark now reports error and compares at equal error (`compare`); the re-tuning itself is not done |
| [#10](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/10) | Document the FMM in this README | status, FMM section, input contract and layout are done; the benchmark section reports per-step times and the error against a full direct sum, and compares at equal error | the benchmark side of 9 is done, so the remaining text follows the re-tuning |

## Conventions and assumptions

- Units are nondimensionalized: G = 1.
- The integrator is symplectic Euler, and the tree is rebuilt every time step.
- Barnes-Hut and the FMM do not conserve momentum exactly, because the pull a body feels from a group is not exactly the pull it exerts back.
- The input contract of Barnes-Hut and the FMM is assumed, not checked:
  - all masses are positive;
  - no two bodies share a position (coincident bodies are unphysical);
  - no body lies exactly on a cell boundary;
  - for Barnes-Hut, bodies are at least 1e-10 apart (closer ones merge into one point mass).
- The FMM has no minimum cell size. A group of more than 64 bodies at exactly one position can never be separated, so building the tree recurses until the stack overflows. This is outside the contract above.

## Layout

```text
src/
├── main.rs            the analyze command: sweep, save, compare with the baseline
├── lib.rs             crate root: docs and module list
├── cli.rs             argument parsing shared by the binaries
├── bin/
│   ├── direct.rs      run direct summation once
│   ├── bh.rs          run Barnes-Hut once
│   ├── fmm.rs         run the FMM once
│   ├── bench.rs       sweep all methods and save, without comparing
│   └── compare.rs     compare two saved runs
├── eval.rs            measuring and comparing the methods
├── eval/
│   ├── sweep.rs       time every method and check its error
│   ├── results.rs     the saved CSV, with commit and machine info
│   └── report.rs      speedup and accuracy plots, summary table
├── shared.rs          Vec3, gravity, RNG, test helpers
├── shared/
│   ├── body.rs        Body (mass, position, velocity)
│   └── system.rs      System: a region of space and the bodies in it
├── direct.rs          direct summation
├── barnes_hut.rs      Barnes-Hut time stepping
├── barnes_hut/
│   └── tree.rs        octree construction and acceleration queries
├── fmm.rs             FMM time stepping
└── fmm/
    ├── README.md      the idea, using a school analogy
    ├── PHYSICS.md     the physics in words, with no equations
    ├── complex.rs     complex numbers
    ├── harmonic.rs    solid harmonics and the expansions built from them
    ├── tree.rs        the tree, the traversal, the downward pass, the accelerations
    ├── operators.rs   re-exports the operators below
    └── operators/     one file per operator: p2m, m2m, m2l, l2l, l2p, p2p
```

`PHYSICS.md` in the repository root compares the three methods in words.

## License

GPL-3.0. See [LICENSE](https://github.com/NonDairyNeutrino/better_n_better_n_body/blob/trunk/LICENSE).
