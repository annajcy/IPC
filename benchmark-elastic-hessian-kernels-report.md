# Benchmark Elastic Hessian Kernels Report

## Setup

- Branch: `exp/elastic-hessian-g-bench`
- Date: `2026-03-25`
- Build: `Release`
- Configure/build command:
  ```bash
  cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release
  cmake --build build/release --target IPC_bin diagnostic -j4
  ```
- Microbenchmark:
  - Command: `./src/Projects/Diagnostic/diagnostic 0 106 input/tetMeshes/block_6x6x6.msh`
  - Mesh: `block_6x6x6`, `1296` tetrahedra
  - Warmup: `5` runs
  - Measured: `20` runs
- Scene benchmark:
  - Script: `bash tools/benchmark-elastic-hessian-kernels.sh`
  - Scene: `examples/block_fixed_end`
  - Time horizon rewritten to `time 1 0.01`, i.e. `100` steps
  - Repeats: `3` per kernel
- Result directory:
  - `output/elastic_hessian_kernels_release_20260325190700`

Important scope note:

- The runtime kernel switch currently affects only the 3D tet elastic Hessian geometry packaging.
- The solver's production gradient path is still the legacy implementation.
- Therefore:
  - `diagMode 106` is the authoritative place for gradient implementation comparison.
  - Scene-level `compGrad` is useful as a stability/noise reference, not as a direct measurement of a switched gradient kernel in the solver.

## Correctness

- Microbenchmark numerical agreement:
  - Gradient:
    - `gop` max abs diff: `2.22045e-15`
    - `kron` max abs diff: `2.22045e-15`
  - Hessian:
    - `gop` max abs diff: `3.63798e-12`
    - `kron` max abs diff: `2.72848e-12`
- Scene-level convergence:
  - Average Newton iterations are identical for all kernels: `119.48`
- Final-state agreement against `legacy_run1/status99`:
  - `gop`: max abs diff `1.3322676295501878e-15`, RMS `3.321496835236607e-16`
  - `kron`: max abs diff `2.4424906541753444e-15`, RMS `6.296266232076962e-16`
- The tail of `sysE.txt` matches across kernels for run 1.

## Microbenchmark Results

Source: `output/elastic_hessian_kernels_release_20260325190700/microbenchmark.txt`

| benchmark | legacy mean (ns/elem) | legacy median | gop mean | gop median | gop speedup | kron mean | kron median | kron speedup |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| gradient geometry-only | 9.28009 | 9.25926 | 6.77878 | 6.73534 | 1.36899 | 42.2294 | 40.6701 | 0.219755 |
| gradient full-element | 402.238 | 396.717 | 384.913 | 381.623 | 1.04501 | 435.444 | 432.645 | 0.923741 |
| hessian geometry-only | 167.098 | 153.582 | 144.478 | 144.258 | 1.15656 | 344.141 | 302.903 | 0.48555 |
| hessian full-element | 1258.84 | 1241.58 | 1494.1 | 1384.87 | 0.842542 | 1565.95 | 1440.62 | 0.803881 |

Interpretation:

- For gradient assembly alone, `gop` is the best implementation:
  - `1.37x` faster than legacy for geometry-only
  - `1.045x` faster for full-element
- The explicit `kron` gradient is mathematically correct, but too expensive to keep as a production gradient path.
- For Hessian geometry packaging alone, `gop` beats legacy by about `15.7%`.
- The full-element Hessian microbenchmark does **not** favor `gop` or `kron`; once SVD/material work is included, the current legacy path remains faster in this isolated per-element benchmark.
- This mismatch is why the scene benchmark matters more than the isolated full-element microbenchmark when deciding the default solver path.

## Scene Benchmark Results

Source files:

- `output/elastic_hessian_kernels_release_20260325190700/scene_metrics.csv`
- `output/elastic_hessian_kernels_release_20260325190700/scene_summary.md`

| kernel | avg compGrad (s) | avg H_elasticity (s) | avg matrixComputation (s) | avg descent (s) | avg Newton iters | compGrad speedup vs legacy | H_elasticity speedup vs legacy |
|---|---:|---:|---:|---:|---:|---:|---:|
| legacy | 0.0205149 | 0.0851349 | 0.0898643 | 0.6626 | 119.48 | 1 | 1 |
| gop | 0.0202132 | 0.0784528 | 0.082772 | 0.649162 | 119.48 | 1.01492 | 1.08517 |
| kron | 0.018851 | 0.0862033 | 0.0900869 | 0.638513 | 119.48 | 1.08826 | 0.987607 |

Interpretation:

- `gop` is the best practical Hessian kernel on this scene:
  - `H_elasticity` improves by about `8.5%`
  - `matrixComputation` also drops
  - Newton iterations and final states remain unchanged
- `kron` is not competitive as the default Hessian path in the scene benchmark:
  - `H_elasticity` is slightly worse than legacy
  - it remains valuable as a direct formula/reference implementation for validation
- `compGrad` differences here should be treated as run-to-run/system noise, because the solver still uses the legacy gradient path in production.

## Conclusion

- If the goal is to replace the 3D tet elastic Hessian geometry packaging in the solver, `gop` is the best candidate from this Release run.
- `kron` is useful as a correctness/reference implementation, but not as the production default.
- The gradient-side `G` operator formulation is also attractive:
  - it is correct to machine precision
  - it improves the isolated gradient microbenchmark
  - but it has not yet been wired into the solver's runtime path, so there is no solver-level gradient conclusion yet
- Recommended next step:
  - keep `legacy` and `kron` for validation
  - promote `gop` to the default Hessian kernel only after one more Release rerun on a larger mesh or a second scenario to confirm the `H_elasticity` gain is stable
