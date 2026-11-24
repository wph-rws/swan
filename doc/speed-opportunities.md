# Further speed opportunities in SWAN

This note records the parts of SWAN that have received little or no speed
work so far, and where large gains are still open. It was written on
24 November 2026 against commit `5e8ab66` on `main`.

## What has already been sped up

Most speed work up to commit `5e8ab66` targeted structured grids with the
common operational physics (Komen and Van der Westhuysen source terms, DIA
quadruplets, LTA and DCTA triads). Together with abrupt underflow, link-time
optimisation, `FREEZE` (skipping settled grid points), coarse-grid
initialisation, Anderson acceleration and the nonstationary work of commit
`22fedc8` (dispersion cache with a changing water level, contiguous `SWSIP`,
SIMD propagation and wind caching), the fork runs 4 to 7 times as fast as
upstream `43e9bbb` at `-O3` on those decks (see
[benchmarks/speed-vs-upstream.md](../benchmarks/speed-vs-upstream.md),
measured on commits `d596a10` and `22fedc8`).

Several other parts of the code were barely touched during that work. The
table below summarises them; each section explains what is happening, how we
know from the code and earlier timings, and what a fix would look like.

## Overview

| Area | Runs that benefit | Main bottleneck | Rough potential | Scope and risk |
| --- | --- | --- | --- | --- |
| 1. Unstructured grids | Triangle meshes (coastal/estuary) | Front-by-front OpenMP barriers, per-bin MPI exchange, no `FREEZE`/SIMD | 2–4× | Medium |
| 2. ST6 source terms | `GEN3 ST6` decks | Per-point heap allocations, scalar loops, repeated tail tables | 2–4× | Small to medium |
| 3. Output and partitioning | Long nonstationary runs, NetCDF, `PARTITION` | Fully serial post-processing and watershed partitioning | 3–6× on output | Small to medium |
| 4. Wave-induced set-up | Coastal runs with `SETUP` | Serial point-SOR solver ($O(N)$ iterations on large grids) | 5–50× on set-up | Medium |
| 5. Exact quadruplets (XNL) | `QUAD IQUAD=8` (WRT) | Fully serial, unvectorised, many allocations | 5–20× | Medium to large |
| 6. Quasi-Coherent Mode (QCM) | Phase-resolving diffraction/scatter (`QCM`) | Fully serial, unvectorised DFT/Wigner and scatter kernels | 3–10× | Medium |
| 7. Cross-cutting architecture | All structured operational runs | `AC2(MDC,MSC,MCGRD)` layout, scaling beyond 6 cores, rare physics, nonstationary `FREEZE` | Varies (1.2–2×+) | Medium to large |

---

## 1. Unstructured grids

**What is going on.** On structured grids the fork runs 5 to 7 times as fast
as upstream, but on unstructured triangle meshes it has only reached about
2 times the speed of the earlier fork, and it scales poorly across threads.
At commit `2466aa4` against `e68e9be`, the unstructured Voordelta mesh
(114,426 vertices) dropped from 198.1 s to 99.5 s on one thread (1.99×) and
from 93.1 s to 49.7 s on four threads (only 2.0× thread scaling from 1 to 4
cores).

**In the code.** Inspecting `src/SwanCompUnstruc.f90` (1,900 lines) shows
four gaps compared with the structured sweep in `SWCOMP`:

- **No SIMD directives and none of the structured accelerators.**
  `SwanCompUnstruc.f90` has no `!$OMP SIMD` loops, and it does not implement
  `FREEZE`, coarse-grid initialisation or Anderson acceleration.
- **Frequent OpenMP synchronisation.** Inside the sweep loop (`sweeploop`),
  `frontloop` runs a separate `!$omp do` (with an implicit barrier) for
  every wave front moving through the mesh. On meshes with many narrow
  fronts, threads spend a large share of time waiting at barriers.
- **One MPI exchange per spectral bin.** At lines 1563–1573, the parallel
  halo exchange calls `metis_exchange_real` inside a double loop over all
  directions and frequencies (`MDC * MSC`, typically 900 to 1,500 separate
  messages per iteration) instead of packing the boundary spectra into one
  exchange.
- **Repeated allocations and setup.** The routine contains 172 `ALLOCATE`
  statements and does not reuse per-thread sweep scratch across time steps
  the way `SWCOMP` does since commit `22fedc8`.

**What could be done.** Pack the MPI halo exchange into one buffer per
iteration (or per sweep), port `FREEZE` and reusable per-thread workspaces
to `SwanCompUnstruc`, vectorise the cell/vertex transport and assembly
loops, and test coarser task or graph scheduling to cut OpenMP barrier
overhead.

---

## 2. ST6 source terms

**What is going on.** Runs that select the ST6 wind-input and whitecapping
physics (`GEN3 ST6`, Zieger/Rogers/Babanin) gained much less than Komen or
Van der Westhuysen runs. At commit `2466aa4`, `examples/source_terms_st6`
was only 1.68× faster than `e68e9be` on one thread (4.30 s to 2.56 s), and
the full ST6 test deck takes about 17 s in the upstream delta check. Commit
`eac0131` trimmed three sums, but the core ST6 routines remain largely
untouched.

**In the code.** `src/SdsBabanin.f90` (2,685 lines) has no OpenMP SIMD
directives and performs heap allocations inside the per-point calculation.
In particular, lines 922–928 allocate eight temporary arrays (`S_IN_L`,
`S_IN1D_L`, `DF`, `CINV_L`, `SIGMA_L`, `STRESS_X`, `STRESS_Y`, `STRESS_S`)
on every visit to a grid point. The high-frequency tail grid (`NF_NEW`,
`SIGMA_L`, `CINV_L`) depends only on the spectral grid, not on the local
wave state, yet it is recomputed at every point. The loops also call scalar
`EXP`, `TANH`, `SIN` and `COS` inside unvectorised nests.

**What could be done.** Precompute the grid-invariant tail arrays once per
run, move the per-point scratch buffers into the existing per-thread
workspace (zero heap allocations in the sweep), and vectorise the direction
and frequency loops in `CALC_SDS` and `SWIND_DBYB`.

---

## 3. Output, spectral partitioning and I/O

**What is going on.** Now that the sweep itself is 4 to 7 times faster, the
time spent computing output quantities, partitioning spectra into wind sea
and swell, and writing files takes up a growing share of long nonstationary
production runs (hourly fields over days or weeks on grids with tens or
hundreds of thousands of points).

**In the code.** Four output files totalling more than 10,700 lines have no
OpenMP and no SIMD directives:

- `src/swanout1.f90` (5,454 lines): `SWOUTP`, `SWOEXA`, `SWOEXD`, `SWOEXF`
  loop serially over every output point (`1 .. MIP` or `1 .. MCGRD`).
- `src/swanout2.f90` (2,106 lines): serial formatting and writing of tables,
  blocks and spectra.
- `src/swn_outnc.f90` (1,732 lines): serial NetCDF assembly and writes.
- `src/SwanSpectPart.f90` (1,461 lines): `SWPART` runs watershed spectral
  partitioning (`PTSORT`, `PTNGHB`, `PT_FLD`, `PTMEAN`) serially point by
  point.

**What could be done.** Most output integrals (`SWOEXA`, `SWOEXD`) and
spectral partitioning (`SWPART`) are independent from one output point to
the next. Parallelising the outer loop over output points with OpenMP (with
thread-local scratch) and vectorising the spectral sums can speed up heavy
output steps by 3 to 6× without changing a printed digit. Buffering ASCII
and NetCDF writes can reduce I/O stalls on large time series.

---

## 4. Wave-induced set-up

**What is going on.** When a coastal deck enables `SETUP`, SWAN solves a
two-dimensional elliptic equation for the mean water-level set-up on every
outer iteration. On fine grids that linear solve can dominate the run time.

**In the code.** `src/swan_wave_setup.f90` (2,205 lines) has no OpenMP and
no SIMD. Inside `SETUP2D` (lines 1905–1966), the linear system is solved by
serial lexicographic point-SOR with relaxation factor `RHOV = 1 - 10/MCGRD`
for grids of 1,000 points or more. Point-SOR cannot be parallelised directly
because each update reads neighbours written in the same pass, and its
iteration count grows roughly linearly with the grid dimension.

**What could be done.** Replace or complement point-SOR with a faster solver
that solves the same discrete equations to the same tolerance:

- **Minimal step:** Red-Black SOR with OpenMP, which keeps the simple
  9-point stencil structure while using all cores.
- **Larger step:** Preconditioned Conjugate Gradient or BiCGSTAB (with
  ILU(0) or Jacobi/line preconditioning), or geometric multigrid, cutting
  both the iteration count and wall time by an order of magnitude on large
  grids.

---

## 5. Exact quadruplets (XNL / WRT)

**What is going on.** Exact nonlinear four-wave interactions (`QUAD
IQUAD=8`, Webb-Resio-Tracy method) are so slow that `quad_xnl.swn` is
skipped in the default `upstream_delta` gate because a single small deck
takes minutes. Anyone who needs XNL for research or reference runs pays a
heavy time penalty.

**In the code.** `src/mod_xnl4v5.f90` (8,936 lines) has no OpenMP, no SIMD
and 126 `ALLOCATE` statements. It has not been profiled or optimised in the
fork. The WRT integration loops perform repeated dispersion calls and
trigonometry (`SQRT`, `COS`, `SIN`) in scalar code.

**What could be done.** Profile a representative XNL deck first to see how
much time goes into setup (`xnl_init`), per-point integration, and memory
allocations. Likely wins include hoisting allocations out of per-point
calls, vectorising the inner interaction sums, and parallelising safely
across grid points or quadruplet configurations.

---

## 6. Quasi-Coherent Mode (QCM)

**What is going on.** SWAN's Quasi-Coherent Mode (`QCM`) models phase-coupled
diffraction and scattering over varying bathymetry. It is currently one of
the slowest routes in the test suite: `examples/qcm/qcm_scatter.swn` takes
about 49 s in `upstream_delta`, and `mpi_qcm` takes about 21 s in CTest.

**In the code.** `src/SwanQCM.f90` (3,505 lines) has no OpenMP and no SIMD,
and has never been tuned for speed. Its Fourier/Wigner transforms
(`SWQCDFT`, `SWQCUFT`, `SWQCWIG`), unstructured gradient routine
(`SwanGradWig`) and scattering terms (`SWQCSCAT`) all run serially.

**What could be done.** Profile `qcm_scatter.swn` to locate the hot kernel
(likely `SWQCSCAT` and the transform loops), then add OpenMP parallelism,
SIMD vectorisation and precomputed tables or FFT reuse where possible.

---

## 7. Cross-cutting and architectural options

Even for regular structured operational runs (Komen/Westhuysen, stationary
or nonstationary), four broader areas remain unexplored:

1. **Memory layout of the spectrum (`AC2`).** SWAN stores the action density
   as `AC2(MDC, MSC, MCGRD)`, with direction as the fastest-varying index.
   Many physics kernels, frequency-shifting loops and the SIMD `SWSIP`
   solver work naturally across frequencies or direction segments, forcing
   repeated copies and transposes into scratch buffers (for example in
   `SWSIP`, `SORDUP`, `SPROSD` and `SWSNL2`). Changing the storage order to
   `(MSC, MDC, MCGRD)` or adopting a tile/point-packed layout would touch
   much of the codebase, so it is a high-effort refactor, but it addresses
   the root cause of memory-bandwidth and vectorisation limits across the
   whole sweep.
2. **Parallel scaling beyond 4–6 cores (OpenMP and MPI).** On six
   performance cores the structured sweep scales by about 3.5 to 4.7×. On
   larger workstations or cluster nodes, two design limits show up:
   - In OpenMP, the row pipeline (`SCHEDULE(STATIC,1)`) ties every thread to
     the slowest row ahead of it. A dynamic task/wavefront scheduler or
     asynchronous tile queue has not yet been tested at 16–64 cores.
   - In MPI (`src/swanparll.f90`, 4,822 lines), SWAN uses a 1D strip
     decomposition along one grid axis, with no OpenMP inside MPI ranks
     tested systematically and no overlap of halo communication with
     interior computation. Moving to 2D domain decomposition or hybrid
     MPI+OpenMP becomes important at high core counts.
3. **Less common physics routes.** Several source and propagation terms have
   had little or no attention: diffraction (`DIFPAR`, spatial smoothing on
   every iteration), `MDIA` quadruplets (`SWSNL3`/`SWSNL4`), `SPB` triads,
   `Madsen` and `Ripples` bottom friction, Bragg scattering
   (`src/SwanBraggScat.f90`, 1,546 lines, no OpenMP/SIMD), and spherical
   coordinates (`KSPHER > 0`, where `SORDUP` and `SPROSD` fall back to
   scalar paths with extra trigonometry; see
   [vectorization-audit.md](vectorization-audit.md)).
4. **Nonstationary calm/unchanged point skipping.** `FREEZE` currently
   applies only to stationary runs. In coastal nonstationary runs with large
   sheltered areas (harbours, back-barrier basins or calm periods), every
   wet point is still updated in full at every time step even when its
   forcing and neighbours have barely changed. A conservative nonstationary
   skip criterion (or multi-rate update) could save substantial work on
   large coastal domains, though it requires careful conservation and
   accuracy checks.

---

## Recommended way to pick the next step

Before changing code in any of the areas above:

1. Pick one representative deck that matches real production or research
   work.
2. Profile it on the current `main` (Linux `perf` / Callgrind for
   instruction breakdown, native Windows P-cores for wall-clock baseline
   against upstream `43e9bbb`).
3. Lay out 2 to 4 concrete options — from minimal low-risk fixes (such as
   removing per-point allocations or packing MPI messages) to larger
   algorithmic changes (such as replacing the `SETUP2D` solver or changing
   `AC2` layout) — before editing source files.
