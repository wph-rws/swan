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

**Baseline measurements (24 November 2026, commit `5e8ab66`).** Measured
under WSL2 (`taskset` on pinned logical CPUs, OpenMP+NetCDF Release build
with `gfortran 16.2`, `SWAN_LTO=OFF`) on the nonstationary Voordelta deck
(131 × 141 = 18,471 grid points, 9,072 wet points, 36 directions, 25
frequencies, 10 steps of 1 min with output at all 11 timestamps):

| Variant | 1 thread total | 1T output | 4 threads total | 4T output | Output share (4T) | Main cost (`perf`) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `no_output` (compute only) | 2.79–2.92 s | 0.00 s | 1.23–1.31 s | 0.00 s | 0% | — |
| `block_nc` (12 quantities, NetCDF) | 3.51 s | 0.60 s | 1.75 s | 0.43 s | 24.8% | `SWOEXA` (14.4% 1T), `SWOINA` (1.3%) |
| `block_mat` (12 quantities incl. `TRANSP`+`FORCE`, `.mat`) | 4.16 s | 1.37 s | 2.40 s | 1.17 s | 48.8% | `SWOEXA`, `SWOEXF`, `FLUX`, `SWOINA` |
| `block_ascii` (same, ASCII) | 4.79 s | 2.00 s | 2.82 s | 1.59 s | 56.4% | Same + ASCII formatting (`__printf_fp_buffer`, ~0.4 s) |
| `partition_nc` (`HSIGN` + `PTHSIGN/PTRTP/PTDIR/PTDSPR`, NetCDF) | 6.09 s | 3.18 s | 3.97 s | 2.66 s | 66.9% | `PT_FLD` (29.6%), `PTSORT` (5.3%), `PTMEAN` (4.9%), `SWPART` (4.3%) |
| `partition_ascii` (same + `PTWLEN`/`PTWFRAC`, ASCII) | 7.33 s | 4.41 s | 5.44 s | 4.13 s | 75.9% | `SWPART` (~3.2 s) + ASCII writes (~1.2 s) |
| `spec_2500_ascii` (`FRAME` 50×50, ASCII `.sp2`) | 3.55 s | 0.64 s | 1.90 s | 0.59 s | 30.9% | `WRSPEC` (ASCII formatting) + `SWOINA` |
| `spec_2500_nc` (`FRAME` 50×50, NetCDF `.nc`) | 2.96 s | 0.04 s | 1.24 s | ~0.0 s | ~0–3% | NetCDF spectral writes are already negligible |

NetCDF writing itself takes almost no time here; the bottleneck is serial
computation of output fields (`SWOEXA`, `SWOEXF`, `SWOINA`) and watershed
partitioning (`SWPART`), plus serial ASCII formatting for `.blk`/`.sp2`.

**Concrete options for Area 3 (minimal to larger):**

1. **Option 1 — OpenMP over output points (`SWOEXA`, `SWOEXF`, `SWIPOL`,
   `SWPART`) and removal of per-point heap allocations.** Initialise
   `NEIGH` in `PTNGHB` once before the loop, parallelise `IP = 1 .. MIP`
   with thread-private scratch (`ACLOC`, `WK`, `CG`, `NE`, `NED`, `XPT`)
   and safe guards for `LTRACE`/`ITEST`/surfbeat, and remove per-point
   `ALLOCATE(XPT)` and temporary `TRANSPOSE(ACLOC)`. Expected 2.5–3.5×
   faster output on 4–6 cores, bit-identical; little single-thread gain.
2. **Option 2 — Option 1 plus single-thread speedups in `SWPART`, `SWOINA`
   and `SWOEXA`.** Hoist `WN(IS)**OUTPAR(3)` out of the double loop in
   `PTMEAN` (currently 1,728 `powf` calls per grid point), inline the FIFO
   queue operations in `PT_FLD`, fill `ZP` directly without transposing
   `ACLOC`, remove the redundant `ACLOC = 0.` pass in `SWOINA` and add a
   direct copy fast path for exact grid points (`COMPGRID` without
   obstacles), and avoid unnecessary `KSCIP1` work in `SWOEXA`. Expected
   1.5–2× extra single-thread speedup and 4–6× overall output speedup on
   4–6 cores while preserving bit-identical output.
3. **Option 3 — Option 2 plus parallel ASCII formatting (`SBLKPT`,
   `WRSPEC`).** Format rows/blocks into per-line text buffers in parallel
   and write sequentially. Cuts the remaining 0.4–1.2 s of ASCII
   formatting by 2–3× on 4+ cores, at the cost of extra I/O buffer code;
   no benefit for NetCDF or MATLAB outputs.
4. **Option 4 — Option 2 (or 3) plus caching `SWOEXC` (`CVMESH`) across
   time steps and optional `NF90_SYNC` control.** Reuse fixed output point
   lookups (`XC`, `YC`, `CROSS`, `IONOD`) and `VOQ` buffers across time
   steps, and make per-step `NF90_SYNC` configurable for slow or networked
   storage (trading crash-safety of partial `.nc` files for throughput).

**Status (24 November 2026, branch `speed-opportunities`).** Options 1 and 2
are implemented in `src/swanout1.f90`, `src/SwanSpectPart.f90` and
`src/swan_structured_output_interpolation.f90`. Measured on the same
nonstationary Voordelta deck (WSL2, `taskset`, OpenMP+NetCDF Release build
with `gfortran 16.2`, `SWAN_LTO=OFF`, 10 steps / 11 output timestamps):

| Variant | Before (4T out / tot) | After (4T out / tot) | After (6T tot) | Output speedup (4T) | Bit-identical to `5e8ab66` |
| --- | ---: | ---: | ---: | ---: | --- |
| `block_mat` (12 quantities incl. `TRANSP`+`FORCE`) | 1.17 s / 2.40 s | 0.24 s / 1.56 s | 1.43 s | 4.9× | Yes (1T, 4T, 6T) |
| `block_ascii` (same, ASCII) | 1.59 s / 2.82 s | 0.60 s / 1.93 s | 1.79 s | 2.7× | Yes (1T, 4T, 6T) |
| `partition_nc` (`HSIGN` + 4 partition fields) | 2.66 s / 3.97 s | 0.73 s / 2.06 s | 1.69 s | 3.6× | Yes (1T, 4T, 6T) |
| `partition_ascii` (`HSIGN` + 6 partition fields) | 4.13 s / 5.44 s | 2.22 s / 3.55 s | 3.15 s | 1.9× | Yes (1T, 4T, 6T) |

On one thread, `partition_nc` output dropped from 3.18 s to 2.25 s (1.4×)
and `block_mat` output from 1.37 s to 1.04 s (1.3×). What remains in
`block_ascii` and `partition_ascii` is mostly serial ASCII formatting
(Option 3).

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
4. **Nonstationary calm/unchanged point skipping.** `FREEZE` previously
   applied only to stationary runs. In coastal nonstationary runs with large
   sheltered areas (harbours, back-barrier basins or calm periods), every
   wet point was still updated in full at every time step even when its
   forcing and neighbours had barely changed. A conservative nonstationary
   skip criterion saves substantial work on large coastal domains.

**Status (24 November 2026, branch `speed-opportunities`).** Three options
were implemented and measured against the unmodified baseline `5e8ab66`
(`gfortran 16.2`, `-O3`, `SWAN_LTO=OFF`, WSL2 with `taskset`):

1. **Spherical coordinates (`KSPHER > 0`) brought to Cartesian speed**
   (`src/swancom1.f90`, `src/swancom5.f90`): precomputed `COS(lat)` and
   `TAN(lat)/REARTH` once in `SWCOMP`, enabled the SIMD `DIRECT_ADV` fast
   path and `SPROXY` caching for `KSPHER > 0` in `STRSXY`, `SORDUP` and
   `SANDL` (scaling `Y1`/`Y2` by `st_cos(IC)/st_cos(1)` while keeping the
   exact `KSPHER == 0` Cartesian expression untouched), and windowed `DSPHER`
   over active directions.
   - Voordelta 131×141 stationary (8 iters, 1T): spherical dropped from
     `2.24 s` to `1.84 s` (**1.22× faster**, matching Cartesian `1.96 s`,
     within 1 ULP `1e-4` m); Cartesian stationary remained byte-identical.
   - Voordelta 131×141 nonstationary S&L (10 steps, 1T): spherical dropped
     from `3.62 s` to `2.93 s` (**1.24× faster**, byte-identical to
     `5e8ab66`); Cartesian nonstationary remained byte-identical.
   - On `examples/spherical/spherical.swn`, 1–2 iterations match to 0.000 m;
     after 15 unsettled iterations 2 of 273 points shift by 1 mm (`0.001 m`)
     from 1-ULP rounding in the fused spherical advection.

2. **Less common physics routes** (`src/swancom4.f90`, `src/swancom5.f90`,
   `src/SwanBraggScat.f90`):
   - `FAC3WW`: hoisted spectral-grid interpolation `QTRI1` out of the spatial
     loop for `ITRIAD = 2, 3`, parallelised `DO IP = 2, MCGRD` with OpenMP
     for all triad methods (`1, 11, 2, 3, 5`), skipped dry points, and
     reused per-thread `QTRI2` rows when consecutive points share depth.
   - `SWFTIM` (`SPB`/`FTIM`): precomputed active-direction spectra and
     vectorised the inner loop with `!$OMP SIMD` in identical accumulation
     order.
   - `SWSNL3` / `SWSNL4` (full-circle DIA and MDIA): inverted frequency and
     direction loops for unit-stride SIMD on `UE`/`SA1`/`SA2`/`SFNL`.
   - `DIFPAR`: dropped unused refractive-index outputs from `KSCIP1` and
     cached dispersion across consecutive points of equal depth.
   - `SWFBXY` (`SwanBraggScat.f90`): parallelised the grid-point loop with
     OpenMP.
   - Measured speedups (all **100% bit-identical** to `5e8ab66`):
     `triad_spb` **1.21×** (1T: `0.055 s → 0.045 s`) and **1.41×** (4T:
     `0.057 s → 0.041 s`); `src_fric_madsen` **1.32×** (`0.330 s → 0.249 s`);
     `src_fric_ripples` **1.31×** (`0.395 s → 0.301 s`); `quad_mdia`
     **1.07×** (`0.162 s → 0.151 s`).

3. **MPI scaling, hybrid MPI+OpenMP, and nonstationary `FREEZE`**
   (`src/CMakeLists.txt`, `src/parallel/swan_mpi_backend_*.f90`,
   `src/parallel/swan_sweep_exchange_backend_*.f90`, `src/swancom1.f90`,
   `src/swan_numerics.f90`, `src/swanpre1.f90`, `src/swanmain.f90`):
   - **MPI wavefront + `COMPDA` batching**: replaced the ~45 per-column
     blocking `COMPDA` halo exchanges at the end of every iteration with one
     non-blocking `exchange_swan_fields` batch per neighbour; in
     `receive_sweep_row`/`send_sweep_row`, skipped inactive (`KGRPNT == 1`)
     boundary points, packed all active stencil points (1–3) per row into a
     single message (zero-copy when 1 point), and used per-row tags
     (`100 + MOD(row, 32000)`, within the 32767 that MPI guarantees).
   - **Hybrid MPI+OpenMP (`-DMPI=ON -DOPENMP=ON`)**: removed the CMake
     exclusion, initialised MPI with `MPI_INIT_THREAD(MPI_THREAD_MULTIPLE)`
     when OpenMP is active (with more than one thread per process `SWCOMP`
     stops with a message when the library does not provide it, since
     worker threads then call MPI), fixed transposed `LLOCK` dependencies
     (on a repeating grid the first column does not wait for the last, as in
     the serial sweep) and
     `INSAC`/`SACCUR`/`SWSTPC` halo bounds under hybrid execution, and
     enabled tiled 2D OpenMP sweeps per rank under `JAC=ON`. On Voordelta
     (16 iters, bit-identical across all modes): pure MPI 6 ranks had a
     1.33× 1D-strip wavefront critical-path imbalance (`74.6 ms/iter`),
     whereas hybrid `2 ranks × 3 threads` drops strip imbalance to 1.05× and
     reaches **`69.7 ms/iter`**, matching pure OpenMP 6T (`70.3 ms/iter`);
     on 4 workers hybrid `2R × 2T` reaches **`86.7 ms/iter`** (beating both
     pure OpenMP 4T at `92.7 ms/iter` and pure MPI 4R at `95.0 ms/iter`).
   - **Nonstationary `NUMERIC FREEZE [tol]`**: on by default like the
     stationary option, and switched off by `FREEZE 0`. When a sweep reaches
     a grid point without wind whose spectrum, and every spectrum its update
     reads, has no bin above the level at which a spectrum with all bins at
     that level has Hs = `[tol]` m, `SWCOMP` leaves the point out
     (`CALM_STENCIL`). Because the test is made in the sweep, waves that come
     in from upwind in the same time step, also after a jump of the boundary
     with BSBT steps of more than ten cells, wake the point up at once; Hs
     changes by no more than about `[tol]`. On Voordelta run nonstationary
     from rest without wind (20 steps of 2 minutes, 4 threads): a third of
     the point updates left out, `max |dHs| = 0.002 mm`, and a sixth less
     processor time (under Linux on a busy machine, so no wall-clock time).

**Assessment of Option 4 (`AC2` memory layout refactor) after Options 1–3.**
Profiling the updated binary (`perf` on Voordelta, 1T) shows:

| Kernel | Cart. Stat. | Spher. Stat. | Cart. Nonstat. S&L | Native stride of `AC2(MDC,MSC,MCGRD)` |
| --- | ---: | ---: | ---: | --- |
| `SANDL` / `SORDUP` + `STRSXY` | 8.2% | 7.7% | 25.3% | Unit-stride over `ID` (already optimal) |
| `SWSNL2` (DIA) | 16.2% | 16.3% | 15.0% | Scratch `UE(IS,ID)`; transpose is ~1% |
| `SINTGRL` | 13.3% | 12.9% | 8.2% | Unit-stride over `ID` (already optimal) |
| `STRSD` + `RESCALE` + `SWPSEL` | 15.3% | 15.3% | 16.4% | Unit-stride over `ID` (already optimal) |
| `SOLMAT_KERNEL` (`SWSIP`) | 6.1% | 5.5% | 5.7% | Runs on thread-local scratch |
| `__memmove` (all copies incl. `AC1=AC2`) | 5.5% | 5.6% | 5.9% | Mostly `AC1=AC2` & scratch copies |
| `SBOT` + `SWIND3` + `SWCAP` + `PHILIM` | 10.2% | 10.9% | 9.2% | Unit-stride over `ID` (already optimal) |
| `SPROSD` | 3.5% | 3.3% | 2.8% | Frequency-shifting math |

*Verdict: Option 4 is **not worthwhile**.* Roughly 60–75% of the hot loops
already vectorise unit-stride along `ID` — the native fastest index of
`AC2(MDC, MSC, MCGRD)`. Flipping to `(MSC, MDC, MCGRD)` would touch 726
references across 35 source files, severely complicate future upstream
imports, and yield at most 3–5% gross savings on `SWSNL2`/`SPROSD`/`SWSIP`
while risking regressions in `SANDL`, `SORDUP`, `SINTGRL`, `STRSD` and the
source terms (where `MSC` is often smaller than `MDC`). Better remaining
targets are Areas 4–6 (`SETUP2D`, `XNL`, `QCM`) or targeted vectorisation of
`SINTGRL` and `SANDL` within the existing layout.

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
