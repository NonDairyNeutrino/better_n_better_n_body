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
cargo build --release
./target/release/direct                    # direct summation, one run
./target/release/bh  --theta 0.5           # Barnes-Hut at opening angle 0.5
./target/release/fmm --order 4             # FMM at expansion order 4
cargo test                                 # unit tests, FMM and Barnes-Hut accuracy against direct summation
```

Each method is its own binary, so you can run it, time it or profile it alone. They all take the same problem options: `--n` (default 100000), `--seed` (0), `--dt` (0.1) and `--total-time` (1.0). Use `--release`: debug builds are far too slow to say anything meaningful about performance.

### Comparing methods

```sh
cargo run --release --bin bench                       # sweep; writes results/<commit>.csv
cargo run --release --bin compare -- results/*.csv    # writes plots/*.svg
```

`bench` times one full time step of every method over a range of N and parameters (`--ns`, `--thetas`, `--orders`, `--repeats`, `--out`). It also measures each method's error against a **full direct sum over every body**, which is why the largest N dominates the runtime: the default sweep takes about three minutes on one machine. Each run is saved as a CSV named for the git commit (with `-dirty` if the tree had uncommitted changes), so results from different commits can be overlaid.

`compare` reads any number of those CSVs and draws log-log plots: time against N for each method, and error against time at each N. Pass several files to compare commits. The error plot is the one to read: at the same error, the lower curve is the faster method.

### Profiling

Because each method is its own binary, a profile shows only that method. Use [`cargo flamegraph`](https://github.com/flamegraph-rs/flamegraph) (`cargo install flamegraph`; it needs `perf` on Linux):

```sh
CARGO_PROFILE_RELEASE_DEBUG=true cargo flamegraph --bin fmm -o fmm.svg -- --order 4 --n 100000
```

Everything after `--` goes to the program, so the options are the same as for running it directly. Open `fmm.svg` in a browser: wider boxes are where more time is spent, and you can click a box to zoom in. The environment variable adds debug symbols to the release build so the boxes carry function names. It does not change the optimizations, but it does rebuild, so the first run is slow. Swap `--bin fmm` for `--bin bh` or `--bin direct` to profile the others.

Two things to know. `perf` writes a large `perf.data` file (hundreds of MB at N = 100,000) into the current directory, which is git-ignored and safe to delete. And the generated bodies are part of the run, so for short profiles use a larger `--n` or more steps (`--total-time`) so the simulation dominates over setup. The compiler inlines small functions into their callers, so the operators (`p2p`, `m2l` and so on) may appear merged into the traversal that calls them.

### With Docker

Each [release](https://github.com/NonDairyNeutrino/better_n_better_n_body/releases) publishes a container image, so you can run the benchmark without installing Rust:

```sh
docker run --rm ghcr.io/nondairyneutrino/better_n_better_n_body
```

This runs `bench` with its defaults and prints progress to stderr. The other binaries are in the image too: `docker run --rm --entrypoint fmm ghcr.io/nondairyneutrino/better_n_better_n_body --order 4`. To pin a version, use a tag such as `ghcr.io/nondairyneutrino/better_n_better_n_body:0.1.0`. The image is built for `linux/amd64` only.

To build the image yourself:

```sh
docker build -t better-n-better-n-body .
docker run --rm better-n-better-n-body
```

## Benchmarks

Output of `bench`: 100,000 uniform random bodies, **one force evaluation** (a single time step with the bodies at their starting positions), release build, median of 3 runs for Barnes-Hut and the FMM and a single run for direct summation, one machine. The error is measured against direct summation over all 100,000 bodies. "RMS error" is the root-mean-square force error relative to the root-mean-square force; "worst-body error" is the largest relative error on any single body.

| Method              | Time    | Speedup vs. direct | RMS error | Worst-body error |
| ------------------- | ------- | ------------------ | --------- | ---------------- |
| Direct | 41.5 s | 1× | 0 | 0 |
| Barnes-Hut, θ = 0.3 | 9.5 s | 4× | 9.5×10⁻⁴ | 2.5×10⁻² |
| Barnes-Hut, θ = 0.5 | 2.7 s | 16× | 3.5×10⁻³ | 7.8×10⁻² |
| Barnes-Hut, θ = 0.7 | 1.2 s | 35× | 8.0×10⁻³ | 2.0×10⁻¹ |
| Barnes-Hut, θ = 1 | 538 ms | 77× | 2.1×10⁻² | 5.5×10⁻¹ |
| FMM, order 2 | 518 ms | 80× | 2.2×10⁻² | 1.6×10⁰ |
| FMM, order 4 | 1.9 s | 22× | 2.7×10⁻³ | 5.1×10⁻² |
| FMM, order 6 | 5.8 s | 7× | 9.1×10⁻⁴ | 2.5×10⁻² |
| FMM, order 8 | 14.9 s | 3× | 3.5×10⁻⁴ | 8.2×10⁻³ |

Compare methods at equal error, not at equal settings. At the coarsest setting the two are tied (θ = 1.0 and order 2 both take about 0.5 s and give about 2×10⁻²). From there the FMM pulls ahead: order 4 (1.9 s, 2.7×10⁻³) is both faster and more accurate than θ = 0.5 (2.7 s, 3.5×10⁻³), and order 6 (5.8 s, 9.1×10⁻⁴) beats θ = 0.3 (9.5 s, 9.5×10⁻⁴) by about 1.6×. The RMS error hides outliers: at order 2 the worst body is off by more than 100%, against 55% for θ = 1.0.

These are single sweeps on one machine, so expect differences of 10% or more between runs, and treat gaps smaller than that as ties. The previous version of this table showed the FMM at order 2 taking 3.4 s with an error of 6×10⁻³. The FMM has been optimized since, and the separation rule has changed (`SEPARATION`, commit `f10c49d`), so the old FMM rows are no longer comparable. Run `bench` on your own machine for numbers you can trust; the time-against-N plots (`compare`) show how each method scales.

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
| [#9](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/9) | Re-tune the leaf limit and θ; report error next to time in the benchmark | the best leaf size moves whenever the near or far field gets cheaper | the benchmark should compare at equal error |
| [#10](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/10) | Document the FMM in this README | status, FMM section, input contract and layout are done; the benchmark section reports timings and a separately measured error | finish once the benchmark itself reports error (9) |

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
├── lib.rs             crate root: docs and module list
├── cli.rs             argument parsing shared by the binaries
├── bin/
│   ├── direct.rs      run direct summation once
│   ├── bh.rs          run Barnes-Hut once
│   ├── fmm.rs         run the FMM once
│   ├── bench.rs       sweep all methods, write results/<commit>.csv
│   └── compare.rs     plot one or more result files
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
