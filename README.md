# better-n-better-n-body

Better and better algorithms for simulating gravitational N-body systems, in Rust. Each trades a little accuracy for a lot of speed; the code is meant to be read from the simplest to the most sophisticated.

## Algorithms

| Algorithm      | Cost per step | Accuracy knob       |
| -------------- | ------------- | ------------------- |
| Direct         | O(N²)         | none (exact)        |
| Barnes-Hut     | O(N log N)    | opening angle θ     |
| Fast Multipole | O(N)          | expansion order `p` |

**Direct** sums the pull of every body on every other. It is the exact reference the others are checked against. See `src/direct.rs`.

**Barnes-Hut** builds an octree each step and treats a distant cell as one point mass at its center of mass, so a body needs about log N interactions. A cell is approximated when `cell width <= θ × distance to its center of mass` (θ is `resolution` in the code). θ = 0 matches direct summation; larger θ is faster and less accurate. See `src/barnes_hut.rs`, `src/barnes_hut/tree.rs`.

**Fast Multipole Method** does Barnes-Hut's repeated far-cell work once per cell, as a smooth field every body in the cell reads; near neighbours are summed directly. Each step: build the tree (cells split above 128 bodies); up (P2M, M2M); across (far cell pairs convert via M2L, near leaves sum via P2P); down (L2L, then L2P to each body). A higher order `p` (the `order` argument of `fmm::simulate`) is slower and more accurate. Two constants in `src/fmm/tree.rs` matter: `MAX_LEAF_BODIES` (128, chosen in #9 by sweeping 16 to 512 at orders 2 to 6: orders 4 and above are up to 2× faster at 128 to 256 than at 64, order 2 is about 1.3× slower; override with `--leaf-limit` in `bench` and `fmm`) and `SEPARATION` (1.5, the gap between two cells in units of the sum of their half-widths needed for far-field conversion; touching cells are always summed directly). See `src/fmm.rs` and `src/fmm/`; for the idea in everyday terms `src/fmm/README.md`; for the physics in words `src/fmm/PHYSICS.md` and `PHYSICS.md`.

## Running

```sh
cargo run --release                        # sweep every method, save the run, compare with the baseline
cargo run --release -- --set-baseline      # sweep and save the run as the new baseline
cargo test                                 # unit tests, including accuracy against direct summation
```

Always use `--release`. The single-run binaries are `direct`, `bh --theta 0.5` and `fmm --order 4` (all take `--n`, `--seed`, `--dt`, `--total-time`; `n` defaults to 100000). `bench` runs the sweep without comparing. Every binary, including the default command, answers `--help` with its options and defaults, and rejects an unknown option instead of ignoring it, suggesting a close match for a typo (`--theat`: "A similar option exists: --theta").

### Measuring a change

The default command runs every method for 3 time steps (`--steps`) over a range of N and settings (`--ns`, `--thetas`, `--orders`), 3 repeats each (`--repeats`), and reports the median time **per step**. Error is measured against a **full direct sum**, on the mean acceleration over the run (with one step, exactly the force error). Results go to `results/<commit>.csv`, with the commit, settings and machine (CPU, governor, OS, build); runs that differ in these are not comparable, and `compare` warns. The default sweep (seven values of N, 1,000 to 100,000) takes about 20 minutes; for a quick look: `--ns 10000,100000 --steps 1 --repeats 1`. `--out`, `--plots` and `--baseline` set the results directory, the plots directory and the baseline file.

The **baseline**, `results/baseline.csv` (the only tracked results file), is the saved "before". Workflow:

1. On the unchanged code, run `cargo run --release -- --set-baseline`, in the same sitting as step 2, on an idle machine.
2. Make your change and run `cargo run --release`. It prints a table and writes plots to `plots/`.
3. If you keep the change, run `--set-baseline` again.

To compare saved files without re-running:

```sh
cargo run --release --bin compare -- results/abc1234.csv                 # against results/baseline.csv
cargo run --release --bin compare -- results/old.csv results/new.csv     # two named files
```

Plots (log-log): `speedup_vs_baseline.svg` (above 1 is faster), `error_ratio_vs_baseline.svg` (above 1 is **less accurate**; read it with the speedup), `error_vs_time_n<N>.svg` and `time_vs_n_bh.svg`, `time_vs_n_fmm.svg`.

**Compare at equal error, not equal settings** (θ = 0.5 and order 4 are not equally accurate). For fixed RMS errors (1×10⁻², 3×10⁻³, 1×10⁻³), `compare` interpolates between swept settings, on log-log axes, to get each method's cost at that error, never extrapolating. It prints this for new against baseline (so trading accuracy for speed is not a win) and for Barnes-Hut against the FMM.

**Timings drift between sessions.** A change is marked `faster` or `slower` only if the repeat ranges do not overlap and it exceeds 10% (identical back-to-back runs moved by up to about 7%). Across sessions it is worse: two sweeps of identical code on the development laptop (8 threads, `powersave`) differed by up to about 57%. The `direct` line in the speedup plot is a control; if it strays from 1 by more than 10%, `compare` warns and plot titles say `(timing drift!)`, and changes within its range mean nothing. Record the baseline and new run close together on an idle, cool machine, ideally with the `performance` governor, and compare methods within one run.

### Profiling

Each method is its own binary, so a profile shows only that method. Use [`cargo flamegraph`](https://github.com/flamegraph-rs/flamegraph) (`cargo install flamegraph`; needs `perf` on Linux):

```sh
CARGO_PROFILE_RELEASE_DEBUG=true cargo flamegraph --bin fmm -o fmm.svg -- --order 4 --n 100000
```

Arguments after `--` go to the program; use `--bin bh` or `--bin direct` for the others. The variable adds symbols (and forces a rebuild). `perf` leaves a large git-ignored `perf.data`, safe to delete. Setup is part of the run, so use a larger `--n` or `--total-time` for short profiles. Inlining may merge operators into their caller.

### With Docker

Each [release](https://github.com/NonDairyNeutrino/better_n_better_n_body/releases) publishes a `linux/amd64` image:

```sh
docker run --rm ghcr.io/nondairyneutrino/better_n_better_n_body
```

This runs `bench` with its defaults; mount a directory to keep the CSV: `-v "$PWD/results:/results" ... --out /results`. Other binaries: `docker run --rm --entrypoint fmm ghcr.io/nondairyneutrino/better_n_better_n_body --order 4`. Pin a version with a tag such as `:0.1.0`. To build it yourself:

```sh
docker build -t better-n-better-n-body .
docker run --rm better-n-better-n-body
```

## Benchmarks

From `results/baseline.csv`: uniform random bodies, 3 steps (`dt` = 0.1), release build, median of 3, one 8-thread laptop CPU. Times are per step. RMS error is the root-mean-square error in the mean acceleration relative to the RMS acceleration; worst-body error is the largest on any one body. At 100,000 bodies:

| Method | Time per step | Speedup vs. direct | RMS error | Worst-body error |
| ------ | ------------- | ------------------ | --------- | ---------------- |
| Direct | 43.5 s | 1× | 0 | 0 |
| Barnes-Hut, θ = 0.5 | 3.3 s | 13× | 3.5×10⁻³ | 7.8×10⁻² |
| Barnes-Hut, θ = 1 | 702 ms | 62× | 2.1×10⁻² | 5.5×10⁻¹ |
| FMM, order 2 | 872 ms | 50× | 2.2×10⁻² | 2.0×10⁰ |
| FMM, order 4 | 1.4 s | 30× | 2.8×10⁻³ | 1.3×10⁻¹ |
| FMM, order 6 | 2.9 s | 15× | 9.0×10⁻⁴ | 4.5×10⁻² |

Time to reach a fixed RMS error, from `compare` (some rows omitted):

| N | Error | Barnes-Hut | FMM | FMM advantage |
| - | ----- | ---------- | --- | ------------- |
| 2,000 | 1.0×10⁻² | 33 ms | 154 ms | 0.21× |
| 10,000 | 1.0×10⁻² | 82 ms | 95 ms | 0.85× |
| 20,000 | 3.0×10⁻³ | 450 ms | 295 ms | 1.53× |
| 50,000 | 1.0×10⁻² | 519 ms | 416 ms | 1.25× |
| 50,000 | 3.0×10⁻³ | 1.5 s | 610 ms | 2.43× |
| 100,000 | 1.0×10⁻³ | 10.5 s | 2.8 s | 3.81× |

**The winner depends on N.** At 2,000 to 10,000 bodies and 10⁻² Barnes-Hut is faster (the FMM takes 1.2 to 4.7 times as long), because the FMM's expansions and tables cost more than they save while the tree is small. They cross over near 20,000 bodies at 10⁻² and near 10,000 at 3×10⁻³. From 50,000 the FMM wins clearly: about 1.2 times faster at 10⁻², 2.4 to 2.7 times at 3×10⁻³ and 2.7 to 3.8 times at 10⁻³. RMS error hides outliers: at order 2 the worst body is off by 200%.

- **Small N is dominated by close encounters.** At N = 1,000 every setting has RMS error of at least 6×10⁻² and it stalls as θ falls or order rises, because some random pair starts very close and step-1 force differences blow up in step 2, so there are no equal-error rows. At N ≥ 10,000 errors are back in the single-step range; `--steps 1` gives the pure force error at any N.
- **Uniform random bodies are the easy case for an octree.** Clustered inputs may move the crossover; see [#12](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/12).
- **Noise.** Timings drift between sessions (see above): direct took 43.5 s here against 50.8 s in the previous sweep.

## Roadmap

Work is tracked as GitHub issues. State as of 2026-11-29.

**Closed**

- [#1](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/1) Fuse and scale the M2L table without `powi` or `isqrt`: done. About 5–6% faster; the 12–14% estimate was a ceiling.
- [#7](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/7) Fewer M2L conversions per cell: done. `well_separated` now uses `SEPARATION = 1.5` in place of the old sphere rule. That is about 2× faster for errors of 3×10⁻³ and above, a tie near 10⁻³ and slower below 2×10⁻⁴, and it beats Barnes-Hut at equal error.
- [#10](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/10) Document the FMM in this README: done. The FMM section, layout, `PHYSICS.md` links, equal-error benchmarks and input contract are all in. The benchmark table was regenerated after #9 changed the leaf limit.
- [#9](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/9) Re-tune the leaf limit and θ: done. Error reporting and equal-error comparison came first. Then `MAX_LEAF_BODIES` went from 64 to 128 after sweeping 16 to 512 at orders 2 to 6 (`--leaf-limit`). At 100,000 bodies order 6 takes 2.9 s instead of 6.4 s and order 4 takes 1.4 s instead of 2.1 s; order 2 is about 1.3 to 1.5× slower, and 128 to 256 are about equal for orders 4 and above. θ is swept (0.3 to 1.0) at equal error.
- [#2](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/2) Precompute the recurrence coefficients in `harmonics`: not planned. `harmonics` is only about 8% of the time and the square roots and division inside it are negligible.
- [#11](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/11) Tighten the M2L inner loop: not planned. The best variant was about 7% faster, below the 10–15% estimate and not worth the complexity. [#5](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/5) would replace this sum.

**Open**

- [#3](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/3) Cache M2L tables by level and relative offset
- [#4](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/4) Evaluate the gradient directly in L2P: O(p²) per body instead of O(p⁴)
- [#5](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/5) Plane-wave M2L, O(p²) per interaction (likely pays off only from order 6 or so)
- [#6](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/6) Speed up P2P (Newton's third law, a direct `1/r³`, contiguous arrays, SIMD)
- [#8](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/8) Reuse buffers, then an arena / struct-of-arrays layout (a large rewrite, later)
- [#12](https://github.com/NonDairyNeutrino/better_n_better_n_body/issues/12) Choose the random distribution of the bodies (evaluation, not FMM)

The last profile (at order 2, after #1 and before #7 changed the separation rule) put M2L at about 40% of the time, P2P at 34% and `harmonics` at 9%. Re-profile before picking the next item.

## Conventions and assumptions

- Units are nondimensionalized: G = 1.
- The integrator is symplectic Euler, and the tree is rebuilt every time step.
- Barnes-Hut and the FMM do not conserve momentum exactly, because the pull a body feels from a group is not exactly the pull it exerts back.
- Input contract for Barnes-Hut and the FMM, assumed and not checked:
  - all masses are positive;
  - no two bodies share a position;
  - no body lies exactly on a cell boundary;
  - for Barnes-Hut, bodies are at least 1e-10 apart (closer ones merge into one point mass).
- The FMM has no minimum cell size. More than 64 bodies at exactly one position can never be separated, so tree building recurses until the stack overflows. This violates the contract above.

## Layout

```text
src/
├── main.rs            analyze command: sweep, save, compare
├── lib.rs             crate root
├── cli.rs             shared argument parsing
├── bin/
│   ├── direct.rs      run direct once
│   ├── bh.rs          run Barnes-Hut once
│   ├── fmm.rs         run the FMM once
│   ├── bench.rs       sweep and save, no comparing
│   └── compare.rs     compare two saved runs
├── eval.rs            measuring and comparing
├── eval/
│   ├── sweep.rs       timing and error
│   ├── results.rs     saved CSV
│   └── report.rs      plots and summary table
├── shared.rs          Vec3, gravity, RNG
├── shared/
│   ├── body.rs        Body
│   └── system.rs      System: region and bodies
├── direct.rs          direct summation
├── barnes_hut.rs      Barnes-Hut stepping
├── barnes_hut/
│   └── tree.rs        octree and queries
├── fmm.rs             FMM stepping
└── fmm/
    ├── README.md      the idea, as a school analogy
    ├── PHYSICS.md     the physics in words
    ├── complex.rs     complex numbers
    ├── harmonic.rs    solid harmonics, expansions
    ├── tree.rs        tree, traversal, downward pass
    ├── operators.rs   re-exports the operators
    └── operators/     p2m, m2m, m2l, l2l, l2p, p2p
```

`PHYSICS.md` in the repository root compares the three methods in words.

## License

GPL-3.0. See [LICENSE](https://github.com/NonDairyNeutrino/better_n_better_n_body/blob/trunk/LICENSE).
