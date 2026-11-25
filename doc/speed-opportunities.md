# Further speed opportunities in SWAN

This note records the parts of SWAN that had received little or no speed
work up to commit `5e8ab66` on `main`, what has been implemented since
then, and where large gains are still open. All the changes described here
are on `main`.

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

Since then, commit `8586b3b` sped up output and partitioning (Area 3,
Options 1–2). Commit `52270ec` covers the spherical grid, secondary physics
and parallel changes in Area 7. Both changes passed all six gates. Area 8
covers spectral integration and S&L propagation without a current (commit
`8ca311f`), and Area 9 the solution in spectral space with a current
(commit `70e397a`).

## Overview

| Area | Status | Runs that benefit | Main bottleneck | Rough potential | Scope and risk |
| --- | --- | --- | --- | --- | --- |
| 1. Unstructured grids | Open | Triangle meshes (coastal/estuary) | Front-by-front OpenMP barriers, per-bin MPI exchange, no `FREEZE`/SIMD | 2–4× | Medium |
| 2. ST6 source terms | Open | `GEN3 ST6` decks | Per-point heap allocations, scalar loops, repeated tail tables | 2–4× | Small to medium |
| 3. Output and partitioning | Options 1–2 done (`8586b3b`); ASCII formatting open | Long nonstationary runs, NetCDF, `PARTITION` | Remaining serial ASCII formatting (output/partitioning itself now 3.6–4.9× faster on 4T) | 2–3× on ASCII only | Small |
| 4. Wave-induced set-up | Open | Coastal runs with `SETUP` | Serial point-SOR solver ($O(N)$ iterations on large grids) | 5–50× on set-up | Medium |
| 5. Exact quadruplets (XNL) | Open | `QUAD IQUAD=8` (WRT) | Fully serial, unvectorised, many allocations | 5–20× | Medium to large |
| 6. Quasi-Coherent Mode (QCM) | Open | Phase-resolving diffraction/scatter (`QCM`) | Fully serial, unvectorised DFT/Wigner and scatter kernels | 3–10× | Medium |
| 7. Cross-cutting architecture | Options 1–3 done (`52270ec`); Option 4 (`AC2` layout) rejected | Spherical, rare physics, MPI/hybrid, calm nonstationary runs | Spherical/rare physics/MPI-hybrid/nonstat `FREEZE` implemented; `AC2` layout refactor not worthwhile | Closed | Closed |
| 8. Structured hot spots (`SINTGRL`, `SANDL`) | Implemented and checked | Spectral integration and nonstationary S&L without a current | Dependent additions in the direction sums and repeated products in the S&L stencil | 7–9% shorter S&L runs on Voordelta | Small |
| 9. Runs with a current | `SWSIP`, `SPROSD` and `STRSSI` done (`70e397a`); `SANDL` with a current open | Decks with a current or a depth that changes in time | Not profiled since the change; the S&L stencil with a current is still computed per frequency | 1.12–1.27× measured so far, on a laptop in light use | Small to medium |
| 10. Nonstationary S&L with a changing depth | Implemented and checked (`22bc76d`) | Nonstationary decks with a water level that changes in time, obstacles, triads | Copies of stencil arrays, unvectorised S&L, BSBT fallback at obstacles, row locks | 11–14% (Windows, Voordelta S&L with water level), 4–6% on Puerto Rico | Medium |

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

**Status (24 November 2026, commit `8586b3b`).**
Options 1 and 2 are implemented in `src/swanout1.f90`, `src/SwanSpectPart.f90`
and `src/swan_structured_output_interpolation.f90` (all six gates green).
Measured on the same nonstationary Voordelta deck (WSL2, `taskset`,
OpenMP+NetCDF Release build with `gfortran 16.2`, `SWAN_LTO=OFF`, 10 steps /
11 output timestamps):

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

At commit `5e8ab66`, four broader areas remained open for regular structured
operational runs (Komen/Westhuysen, stationary or nonstationary):

1. **Memory layout of the spectrum (`AC2`).** SWAN stores the action density
   as `AC2(MDC, MSC, MCGRD)`, with direction as the fastest-varying index.
   Changing the storage order to `(MSC, MDC, MCGRD)` was considered as a way
   to eliminate scratch copies and transposes, at the cost of touching 726
   references across 35 source files. Profiled and **rejected** below after
   Options 1–3.
2. **Parallel scaling beyond 4–6 cores (OpenMP and MPI).** In MPI
   (`src/swanparll.f90`), SWAN used 1D strip decomposition with ~45 separate
   blocking `COMPDA` halo exchanges per iteration, per-point wavefront
   messages (including inactive land points), and a CMake block forbidding
   `-DMPI=ON -DOPENMP=ON`. **Addressed in Option 3a** (commit `52270ec`);
   dynamic OpenMP scheduling at 16–64 cores remains open to test on larger
   hardware.
3. **Less common physics routes and spherical coordinates.** Diffraction
   (`DIFPAR`), `MDIA` quadruplets (`SWSNL3`/`SWSNL4`), `SPB`/`FTIM` triads
   (`FAC3WW`/`SWFTIM`), `Madsen`/`Ripples` runs (`IQUAD >= 3`), Bragg
   scattering (`SWFBXY`), and spherical grids (`KSPHER > 0`, where `SORDUP`,
   `STRSXY`, `SANDL` and `DSPHER` fell back to scalar paths; see
   [vectorization-audit.md](vectorization-audit.md)). **Addressed in Options
   1 and 2** (commit `52270ec`).
4. **Nonstationary calm/unchanged point skipping.** `FREEZE` previously
   applied only to stationary runs, leaving calm or steady areas in coastal
   nonstationary runs computed in full at every time step. **Addressed in
   Option 3b**: in a nonstationary run `NUMERIC FREEZE [tol]` leaves out
   the grid points without waves (commit `52270ec`).

**Status (24 November 2026, commit `52270ec`).**
Options 1 to 3 were implemented, verified across all six gates (`serial`
75/75, `openmp` 80/80, `mpi` 84/84, `strict` 0 untriaged warnings, `pytest`
523 passed, `upstream_delta` 45/45 against `43e9bbb`), and measured against
the unmodified baseline `5e8ab66` (`gfortran 16.2`, `-O3`, `SWAN_LTO=OFF`,
WSL2 with `taskset`):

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
     processor time (commit `52270ec`, under Linux on a busy machine, so no
     wall-clock time).

**Assessment of Option 4 (`AC2` memory layout refactor) after Options 1–3.**
Profiling the updated binary (commit `52270ec`, `perf` on Voordelta, 1T)
shows:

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
targets were Areas 4–6 (`SETUP2D`, `XNL`, `QCM`) and Area 8 (`SINTGRL` and
`SANDL` within the existing `AC2` layout).

---

## 8. Remaining structured hot spots (`SINTGRL` and `SANDL`)

In the Voordelta profile at `52270ec`, `SINTGRL` took 13.3% of the
stationary run and 8.2% of the nonstationary S&L run. `SANDL` took 23.6%
of the nonstationary S&L run. The measurements below compare the changes
in this section with `52270ec`.

### What changed

At every sweep visit, `SINTGRL` needs the action summed over all directions
for each frequency. It now advances four independent sums together while
adding the directions in their original order within each sum. If the
breaker limit rescales the full spectrum, it sums the new spectrum.

`SANDL` projects the spatial weights of the stencil onto each direction
once per point when there is no current. The loop over frequencies then
multiplies each projected weight by the group speed and action density of
the corresponding neighbour. The latitude factors enter the projection on
spherical grids. Grouping the multiplications and additions changes
floating-point rounding. The solve uses the same stencil when an output
request reads the transport budget.

### Runtime

The Windows tests on 24 November 2026 used OpenMP Release builds with
MSYS2 gfortran 16.2 and `OMP_WAIT_POLICY=PASSIVE`. The stationary and
nonstationary decks used the same Voordelta bathymetry. Each thread had a
logical CPU on a separate physical performance core. [Stationary deck](../examples/voordelta/voordelta.swn),
[S&L timing deck](../benchmarks/windows/decks/voordelta_nonstat/INPUT)

| Threads | Logical CPUs | Stationary Voordelta, before / after | Voordelta S&L without current, before / after | Change in S&L time |
| ---: | --- | ---: | ---: | ---: |
| 1 | 12 | 5.50 / 5.17 s | 7.90 / 7.28 s | 8% shorter |
| 2 | 12, 14 | 2.87 / 2.90 s | 4.54 / 4.15 s | 9% shorter |
| 4 | 12, 14, 16, 18 | 1.65 / 1.65 s | 2.76 / 2.57 s | 7% shorter |
| 6 | 12, 14, 16, 18, 10, 0 | 1.35 / 1.37 s | 2.17 / 2.01 s | 7% shorter |

The table gives medians of two alternating runs per build, except for
S&L on six cores. In its first series, the two runs after the change took
1.92 and 3.00 s. A separate series of five runs per build gave the six-core
median in the table, with a range of 2.10–3.24 s before and 1.92–2.16 s
after. The stationary wall times varied between series.

On `quick_test`, Callgrind counted 7,628,810 instructions in `SINTGRL` at
`52270ec` and 6,995,207 after the change (8.3% fewer). On
`nonstationary_regular`, the `SANDL` count went from 949,191,600 to
570,600,240 (39.9% fewer). Both comparisons used serial gfortran 16.2
Release builds.

The trial that cached the square root of the wavenumber gave mixed timings.
On four threads it took 2.05 s on stationary Voordelta versus 1.91 s with
the frequency sums alone. The trial that also projected the current gave
mixed timings and changed printed Hsig by up to 1 mm on the Voordelta
current deck.

### Output and checks

Against `52270ec`, 44 of the 45 decks in the regular upstream delta check
produced byte-identical output files in serial. The two output files of
`nonstationary_regular` changed. Across 1,617 common wet Hsig values, the
largest printed difference was 1 mm (0.085 mm RMS). At the output point
Tm01 changed by up to 0.0043 s. The stored reference records the new output
with the existing tolerance. [Upstream delta inventory](upstream-delta.json)

On Windows, the stationary Voordelta output was byte-identical to the
baseline. On the S&L deck without current, 38 of the 36,288 common wet
Hsig values changed across four output times, by up to 1 mm (0.027 mm
RMS). For each deck, the output files were byte-identical across one,
two, four and six threads. Two Linux repeats of the regular nonstationary
example with six threads on three CPUs gave the same files as well.

The final code passed 75 serial, 80 OpenMP and 84 MPI CTest tests, the
strict compiler check and the regular comparison with upstream
`43e9bbb`. The CTest suites include the byte comparison of runs with
different transport budget requests.

---

## 9. Runs with a current

**What is going on.** When the deck has a current, or a depth that changes
in time, the waves change their relative frequency as they travel. SWAN
then solves the action balance in directions and frequencies together at
every grid point, in `SWSIP`. Before commit `70e397a` the fork solved that
system with its vectorised line-Jacobi sweeps on a packed block only where
every frequency had the same range of directions. With a current that held
at about one grid point in ten; the other points went through the scalar
SIP solver of upstream. `SPROSD` (the propagation velocity in frequency) and
`STRSSI` (the terms of the shift in frequency) also took a scalar path with
a current.

### What changed

- **One packed block for all frequencies** (commit `70e397a`). The packed
  block now covers the direction ranges of all frequencies together. A
  direction outside the range of its own frequency becomes a row that keeps
  its action density, which is also how SIP treats it. Only a range that is
  the full circle, a single direction or empty still goes to SIP. `SOLPRE`
  no longer fills the matrix outside the ranges when `SWSIP` solves the
  system next, because `SWSIP` reads only inside them. Both solvers stop
  when the residual is below `[eps2]` of `SIGIMPL`, but at different places
  within that margin. This is a deliberate difference from upstream for
  speed, not a bug fix; the bug-fix table and
  [upstream-delta.json](upstream-delta.json) list it as such.
- **`SPROSD` and `STRSSI` vectorise with a current** (commit `70e397a`),
  with the same arithmetic per bin, so the output is byte for byte the same.
  gfortran does not vectorise a loop that tests two comparisons of reals
  joined by `.AND.`; `MIN` and `MAX` give the same selection and do.
- **A test against theory** (commit `70e397a`).
  `examples/current_gradient` runs waves on a current that grows linearly
  along a channel, following and opposing, with both `SIGIMPL` and
  `SIGEXPL`, and compares Hs and the mean relative period with the
  conservation of absolute frequency and action flux. Before this, no
  example deck checked the shift in frequency against theory.

### Runtime

Under Windows on the performance cores (MSYS2 gfortran 16.2, OpenMP
Release, the code of `8ca311f` and of `70e397a` in turn, median of three
runs; `benchmarks/windows/bench_b2_1124.ps1` and `build_b2_1124.cmd`). The
laptop was in light use during these runs, so they are not yet in
[speed-vs-upstream.md](../benchmarks/speed-vs-upstream.md).
[Voordelta with a current](../benchmarks/windows/decks/voordelta_nonstat_current/INPUT)

| Workers | Voordelta nonstationary with a current, before / after | Speed-up |
| ---: | ---: | ---: |
| 1 | 14.83 / 12.55 s | 1.18× |
| 2 | 9.48 / 7.88 s | 1.20× |
| 4 | 5.31 / 4.18 s | 1.27× |
| 6 | 3.60 / 3.22 s | 1.12× |

The test model `sphys` with a current added
(`doc/measurements/current_decks.py`) took 1.46 s before and 1.24 s after
on one worker, and Callgrind counts 38% fewer instructions in the solver
(2.5E9 against 4.0E9). Voordelta without a current took 8.33 s before and
8.39 s after on one worker, with the same output.

### Output and checks

On `sphys` with a current, stopping on its own criterion after 14
iterations as before, Hs differs from `5e8ab66` by up to 1.4 mm (rms
0.2 mm) and Tm01 by up to 0.008 s. Against the same deck solved with
`SIGIMPL EPS2=1.E-7`, the fork lies up to 1.7 mm away (rms 0.21 mm) and
`5e8ab66` up to 2.4 mm (rms 0.19 mm), so the new solve is no further from
the tighter solution than the old one. Among the example decks one of the
77 values of Tm01 in `current_box` changes, by 0.001 s.
`examples/current_gradient` stays within 0.5% of theory. The output is the
same on 1, 2, 4 and 6 workers.

### What is still open

- **Time again on a quiet machine**, and then record the times in
  `speed-vs-upstream.md`, with a comparison against upstream `43e9bbb`.
- **Profile the current deck after the change.** Where the time goes now
  has not been measured; the steps below are guesses until it has.
- **`SANDL` with a current.** Area 8 projects the stencil weights onto the
  directions once per point only without a current. A trial that also
  projected the current gave mixed timings and changed printed Hsig by up
  to 1 mm on the Voordelta current deck, so it was left out.
- **The ranges that still go to SIP** (full circle, a single direction,
  empty). How often they occur on real decks with a current has not been
  counted.

---

## 10. Nonstationary S&L with a changing depth

**What is going on.** A nonstationary run with the S&L scheme and a water
level that changes in time cost about twice as much per iteration as a
stationary one. A profile of Voordelta run nonstationary (6 steps of 5
iterations, with a changing water level, three obstacles, triads or a
current) showed where: `SWSIP` (16%), `SANDL` (11%, 15% with a current),
which the compiler did not vectorise because of tests inside its
direction loop, the BSBT fallback at obstacles (6%), copies of the
stencil arrays in `SWAPAR` (5%), and on four threads the spin on the row
locks of the sweep (17%).

### What changed (commit `22bc76d`)

- **The stencil reads the dispersion cache directly.** `SANDL`, `SORDUP`,
  `STRSXY` and `SPROSD` take the group velocity and wave number of the
  neighbours from `m_propcache` instead of a copy per point visit; `SWAPAR`
  copies only the centre point. Between time steps `SWAPRE` swaps the
  current and previous cache with `MOVE_ALLOC` when the old level equals
  the previous new one, and `FAC3WW` takes the triad coefficients' wave
  numbers from the cache, except with a mud layer, whose cache holds the
  muddy wave number.
- **`SANDL`, `STRSXY`, `SPROSD` and `SWPSEL` vectorise.** The tests moved
  out of the direction loops; `STRSXY` handles an obstacle per point
  (`OBREDF`) instead of leaving the fast path for the whole deck as soon as
  it has one obstacle; the direction factors of `SPROSD` are worked out
  once per direction instead of once per bin, and are added in the order of
  the old loop, so the output stays the same to the last bit.
- **`SWSIP`** keeps one row of frequency coupling when it is the same in
  every direction, skips the last residual pass when the pivots and the
  correction bound the residual well below the limit (a sum of the
  correction catches a NaN that a vectorised maximum would miss), and
  clears the border of the residual only for the SIP fallback.
- **The row pipeline** of the sweep waits on a padded counter per row
  instead of a lock per grid point.
- **Per time step**: the calm-point check of `FREEZE` is off in a step in
  which every wet point has wind (and starts again from nothing when it
  comes back), `AC1 = AC2` is copied in parallel, and a bottom that does
  not vary in time is taken from `JBOTLV` instead of being interpolated
  again.

### Output and checks

`doc/measurements/compare_builds.py` now also has nonstationary decks with
a water level that rises, stays, falls until part of the grid is dry and
rises again, with an obstacle, a current, triads, mud, `DIRIMPL DEP`, a
curvilinear grid, a wind field with calm parts and no wind. On 116 of the
117 decks (examples and small decks, without the exact quadruplets) the
output is byte for byte that of `50be2c5`, serially and on 1, 2 and 4
threads; on the last, with the budgets as output, RADS differs by at most
1E-13 at a few boundary points (values up to 1.6E-5).

### Runtime

Measured under WSL2 (`taskset`, median of three runs in turn against
`50be2c5`, OpenMP Release) on Voordelta nonstationary, 6 steps of 5
iterations with a changing water level and three obstacles: 13.5% less time
on one thread and 14.3% on four; 13.7% and 14.5% with triads; 14.6% and
15.6% with a current. Under Windows on the performance cores, against
`70e397a`: 11 to 14% less on the S&L deck with a changing water level and
9 to 13% less with a current on 1 to 6 workers, 4 to 6% less on Puerto
Rico, and the same on Voordelta stationary and the so-rp deck (25 November
2026, `471f379`, section "The nonstationary work of 25 November 2026" of
[speed-vs-upstream.md](../benchmarks/speed-vs-upstream.md)).

---

## Recommended way to pick the next step

The highest-yield open areas now are **Area 4** (`SETUP2D` solver for
`SETUP` decks), **Area 5** (`XNL`), **Area 6** (`QCM`), **Area 1**
(unstructured grids), and **Area 2** (`ST6`). The rest of **Area 9**
(runs with a current) is smaller, but it touches many operational decks.
Before changing code in any of these areas:

1. Pick one representative deck that matches real production or research
   work. Two validation cases now also serve as speed tests against
   upstream, with scripts in `benchmarks/windows/`: the
   nonstationary Puerto Rico deck (12 hours with a changing water level)
   and the 21 stationary hours of Columbia River, a chain of four nested
   grids. On 24 November 2026, at the source of `70e397a`, the fork ran
   them 4.6 and 4.8 times as fast as upstream on six workers
   ([speed-vs-upstream.md](../benchmarks/speed-vs-upstream.md)).
2. Profile it on the current `main` (Linux `perf` / Callgrind for
   instruction breakdown, native Windows P-cores for wall-clock baseline
   against upstream `43e9bbb`).
3. Lay out 2 to 4 concrete options — from minimal low-risk fixes (such as
   removing per-point allocations or packing MPI messages) to larger
   algorithmic changes (such as replacing the `SETUP2D` solver or
   parallelising `XNL`/`QCM`) — before editing source files.
