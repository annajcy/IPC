# Fixed-End Block Example

A 6×6×6 tetrahedral block with one face fixed (Dirichlet BC), deforming under gravity.

## Purpose

Benchmark the original IPC solver against the rtr2 IPC implementation using identical geometry and material parameters.

## Parameters

| Parameter | Value |
|-----------|-------|
| Grid | 6×6×6 cells |
| Spacing | 0.2 m |
| Vertices | 343 |
| Tetrahedra | 1296 |
| Time step (dt) | 0.01 s |
| Density | 1000 kg/m³ |
| Young's modulus | 1e5 Pa |
| Poisson's ratio | 0.4 |
| Energy model | Neo-Hookean |
| Boundary condition | x=0 face fixed (zero velocity DBC) |
| Translation | (0, 1.4, 0) — elevated above ground |

## Usage

```bash
# Build (first time only)
./build_local.sh

# Run
./examples/block_fixed_end/run.sh
```

## Benchmark Results (Apple Silicon, 2026-03-23)

- **Per time-step: ~370–430 ms** (2–3 Newton iterations, no collisions)
- ~138 steps completed in 60 seconds
- Linear solver: Eigen SimplicialLDLT (no CHOLMOD)

### Comparison with rtr2 implementation

The rtr2 IPC system uses a simpler Newton solver (no CCD, no barrier energy) and achieves comparable or better per-step times on the same mesh.
