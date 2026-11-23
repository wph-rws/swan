# Vectorization audit on Windows

The audit was made on 22 November 2026, on the sources of that day. Its
reference is the sweep change of that day in its first form, before the
source terms were vectorised; in the history that change is commit
`beeafae` as a whole. The audit also covers `51fa9a9` and two later
states: the sweep change with the vectorised source terms and the Anderson
solver (`beeafae` and `d3c9260`, with a local change of `STRSD` in
`swancom5.f90`), and `51fa9a9` with the start from a
coarser grid (`swan_coarse_init.f90` and `swan_coarse_solution.f90`,
commit `ceb9d7a`).

## How to read the report

Use native Windows MSYS2 UCRT64 gfortran 16.2.0 Rev6 with the ordinary
Release flags and add `-fopt-info-vec-all` to the Fortran flags. For
example, from a Windows command prompt with the UCRT64 tools in PATH:

```bat
cmake -S . -B build-vector -G Ninja -DCMAKE_Fortran_COMPILER=C:/msys64/ucrt64/bin/gfortran.exe -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF -DCMAKE_Fortran_FLAGS=-fopt-info-vec-all
cmake --build build-vector --target swan --parallel 6 > build-vector.log 2>&1
```

Use a clean build directory for each configuration. A report can give
both a success and a miss on one source line because the compiler
specializes the loop for different inputs. It also reports attempts
on outer loops whose inner loops already use SIMD, and attempts on
loops that the compiler rewrites as `memset`. Inspect the arithmetic
loop on the branch that the input deck runs, and use timings to
establish a change in runtime.

| Build | Fortran source files | Source lines with a reported vectorized loop | Source lines with only misses |
| --- | ---: | ---: | ---: |
| `51fa9a9`, OpenMP | 149 | 591 | 1,990 |
| `51fa9a9` with the coarse-grid start, OpenMP | 151 | 598 | 2,010 |
| Sweep change, first form, serial | 149 | 582 | 2,007 |
| Sweep change, first form, OpenMP | 149 | 582 | 2,023 |
| Sweep change, first form, MPI | 149 | 582 | 2,009 |
| Sweep change with vectorised source terms, OpenMP | 150 | 602 | 2,075 |

The counts group the compiler messages by source file and line.
Successes include lines with both a success and a miss. These are
builds of the SWAN executable with the default optional backends and
the parallel mode shown. Optional configurations such as netCDF,
METIS with MPI and JAC are outside the build matrix.

## Findings in the point computations

| Code | What the compiler does and what limits it |
| --- | --- |
| Geographic transport | The Cartesian `SORDUP` and the contiguous direction loops in `SPROXY`, `SwanPropvelX` and `SwanTranspX` already have 16-byte SIMD paths. There are also scalar paths. The spherical and diagnostic routes through `SORDUP` still have tests and index wrapping inside the loop. |
| Spectral refraction | The `STRSD` fast path of the sweep change carries a pair of face coefficients from one direction to the next. The local change computes the faces separately and several of its contiguous loops already vectorize. The path with the general `ANYBIN` mask still has conditional updates and boundary handling. |
| Spectral transport on unstructured grids | In `SwanPropvelS`, the frequency shift and refraction filled their arrays through a modulo index for each bin. The spherical correction walked frequencies inside directions, with a stride of `MDC`. Both are cases where the storage order can be used without changing the per-bin formulas. |
| DIA quadruplets | In `SWSNL2`, the interaction and redistribution stencils already use SIMD across consecutive frequencies. The sign-dependent Patankar matrix update still misses. The later state splits its direction window and uses `MERGE` there, but with the portable Windows build GCC still reports unsupported control flow. The update also reads `SFNL(I,ID)` across directions while its first index is frequency. |
| Spectral moments and whitecapping | The moments in `SINTGRL` include sums that carry from one frequency to the next. The later state vectorizes per-frequency products and then sums the results in order. It also vectorizes two `PHILIM` loops and additional `SWCAP` updates. Treat the scalar summation order as part of the result when testing speed changes that must be byte-identical. |
| Dissipation and triads | `ADDDIS` already uses SIMD for the common three-term budget when built with OpenMP. The main collinear `SWDCTA` interaction loop already uses SIMD across directions. In `SWLTA` the main calculation walks frequencies at fixed direction. The frequency loop uses lower-harmonic bounds and writes the first-index direction arrays with a stride. The frequency-conditional updates and the signed matrix update are separate opportunities; commit `c6a914f` takes both. |
| Matrix solve and sweep | `SOLMT1` uses the previous row during elimination and the next result during back-substitution. The sweep also reads the spectra of places it has just updated. Forcing SIMD over those iterations would change the computation. A vector algorithm would have to work on independent systems and account for their different bounds and storage layout. |
| Rare paths | Reporting, file I/O, error handling and many grid searches also produce misses. In particular, trace writes inside a loop are serial work. The corresponding production path matters for speed measurements. |

The OpenMP report for the Anderson solver shows SIMD in the final
blend and in some loops over the small system of coefficients. Its
main dot products still accumulate in order. The coarse-grid report
shows SIMD in the inner spectral sum and in the array expressions
that build and apply the coarse solution. The outer loops follow
grid indices, check wet neighbours and contain separate inner loops.
These are compiler findings for the two opt-in features.

## Spectral velocities on unstructured grids

Commit `d1325b3` in `SwanPropvelS` uses the existing `direction_segments` routine
to find the contiguous parts of the sweep and its neighbouring bins. Each
bin is filled with the same expression as before. The spherical adjustment
now also uses directions as its inner loop. The Courant limiters keep
their original traversal. They can visit a bin twice in a full circle
with a halo, and a second limiting operation can round differently.

Both the serial and OpenMP reports change from two vectorized loops in
the routine to six, including specialized versions. They show 16-byte
vectors for the new direction loops in frequency shift, ordinary
refraction and the spherical adjustment. A refraction variant remains
scalar. The OpenMP object contains packed single-precision multiplication,
addition and subtraction. The builds use the usual Release
floating-point flags and automatic vectorization.

On native Windows, the nonstationary unstructured example and six
variants produced matching SHA-256 hashes of the wave-height field,
the point table, the 2D spectrum and the unformatted hotfile. The
hotfile contains the final spectrum at every vertex. The variants
use current with Courant limits, diffraction, both current and
diffraction, spherical coordinates, a restricted spectral sector
and a varying water level.
For each deck the tests compared the serial reference and trial on one
P-core and compared the one-thread OpenMP reference with the OpenMP
trial on 1, 2, 4 and 6 threads. The trial also ran twice with 6 threads
on just two P-cores.

## Timings

The timings are of 22 November 2026: the first form of the sweep change
against the same source with the change of `d1325b3`, under
native Windows with UCRT64 gfortran 16.2.0 Rev6 at `-O3`. The
[unstructured Voordelta example](../examples/voordelta_unstructured)
has a 500 m mesh (`generate_mesh.py --spacing 500`, 18,471 vertices).
The deck is forced to eight iterations with
`NUMERIC STOPC NPNTS=101 STAT MXITST=8`, and five pairs ran in
alternating build order with
[`speed_vs_upstream.ps1`](../benchmarks/windows/speed_vs_upstream.ps1).
Windows reported all six logical CPUs as distinct physical P-cores.
The fields and numerical table checksums match across all 50 runs.

| Build and threads | Windows logical CPUs | Reference median (s) | New median (s) | Change |
| --- | --- | ---: | ---: | ---: |
| Serial | 12 | 4.536 | 4.461 | −1.7% |
| OpenMP, 1 | 12 | 4.551 | 4.380 | −3.8% |
| OpenMP, 2 | 12, 14 | 3.849 | 3.605 | −6.3% |
| OpenMP, 4 | 12, 14, 16, 18 | 2.560 | 2.494 | −2.6% |
| OpenMP, 6 | 12, 14, 16, 18, 10, 0 | 2.095 | 2.084 | −0.5% |

The laptop was on mains. There was no other model run or build when
the benchmark started. Windows sampled 5% to 42% total CPU load
before and after the series. Individual runs vary enough to make
these figures indicative. The six-thread median difference is 11 ms.

The checks above are targeted at the changed routine.
