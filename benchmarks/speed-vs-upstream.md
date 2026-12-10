# Speed against upstream

Measured on 15 November 2026 under native Windows, on the fork at commit
`2466aa4`, against upstream TU Delft SWAN 41.51 (`43e9bbb`) and against the
fork before this speed work (`e68e9be`). Every program was built with GNU
Fortran 16.2.0 of MSYS2 (ucrt64), with CMake and Ninja. The machine is a
laptop with an Intel Core Ultra 9 185H: six performance cores, eight
efficiency cores and two low-power efficiency cores.

## How it was measured

- **Performance cores only.** A run on N workers gets the first N of the
  logical CPUs 12, 14, 16, 18, 10 and 0: one logical CPU on each of the six
  performance cores. Windows keeps a process on the CPUs it is given; WSL
  does not tell which CPU is which kind of core. There are never more than
  six workers.
- **In turn.** Within a series the two programs run right after each other
  on the same CPUs, and which goes first alternates. A table gives the
  median of three runs, or of five where the caption says so.
- **Mains power**, checked before and after every series.
- **Not a quiet machine.** The laptop was in use. Windows showed 0 to 16%
  load before and after the series, and all times are 5 to 10% higher than
  those of the same programs a day earlier. The factors hold, because the
  runs alternate; an absolute time is good to about a tenth.
- **Same answer.** In every series of the first two sections all runs of
  both programs gave the same block files and the same numbers in the site
  table.

The numbers of the first three sections are those of 15 November. More
work was taken out on 17, 18, 21 and 22 November 2026, each in a section of
its own. "The fork at `d596a10` against upstream, 23 November 2026" has the
tables of the first sections for the fork as it is now (`d596a10`, against
the upstream times of 21 November): 5.3 times as fast as upstream on one
core with both at `-O3`, and 7.6 times against upstream as it builds
itself.

The measurement script is [`windows/speed_vs_upstream.ps1`](windows/speed_vs_upstream.ps1);
[`windows/`](windows/) holds the build commands, the scripts of each series
and the timings ([`windows/results/series.json`](windows/results/series.json)).
The last section says how to repeat it.
[`figures/`](figures/) draws two charts from these results: the factor
against upstream per deck of the speed suite of 1 to 2 December 2026, and
the four field and operational cases on six workers
(`python3 benchmarks/figures/speed_charts.py`).

Upstream comes in two builds. Its own CMake builds with build type None,
which compiles at `-O`; the fork builds Release at `-O3`. The second build
of upstream is at `-O3` as well, so that only the source differs.

## The fork against upstream, Voordelta

`examples/voordelta`: a regular grid of 131 x 141 points, 36 directions and
25 frequencies, stationary, 9050 wet points.

One core, both programs built without OpenMP or MPI:

| Upstream build | Upstream | Fork | Fork vs upstream |
|---|---:|---:|---:|
| default (`-O`) | 42.15 s | 10.84 s | 3.89x |
| `-O3` | 30.28 s | 11.02 s | 2.75x |

OpenMP threads:

| Workers | Upstream default | Fork | Factor | Upstream `-O3` | Fork | Factor |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 44.13 s | 10.92 s | 4.04x | 32.94 s | 11.28 s | 2.92x |
| 2 | 25.11 s | 6.70 s | 3.75x | 18.56 s | 6.80 s | 2.73x |
| 4 | 13.30 s | 3.92 s | 3.39x | 10.36 s | 4.14 s | 2.50x |
| 6 | 10.37 s | 3.18 s | 3.27x | 8.39 s | 3.44 s | 2.44x |

MPI processes (MS-MPI 10.1):

| Workers | Upstream default | Fork | Factor | Upstream `-O3` | Fork | Factor |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 43.44 s | 11.84 s | 3.67x | 31.30 s | 11.28 s | 2.78x |
| 2 | 29.29 s | 7.35 s | 3.99x | 20.04 s | 7.10 s | 2.82x |
| 4 | 16.84 s | 4.40 s | 3.83x | 11.76 s | 4.31 s | 2.73x |
| 6 | 13.57 s | 3.45 s | 3.94x | 9.89 s | 3.35 s | 2.95x |

Upstream's OpenMP build needs help to compute at all under Windows. This
compiler reads some `THREADPRIVATE` variables as ordinary global variables
as soon as it optimises, and upstream then gives Hsig 0 everywhere. With
`-fno-ivopts` (and at `-O3` also `-fno-ipa-cp-clone`) it computes right, and
those are the builds in the table; they are 6 to 8% slower on one thread
than upstream's serial build. The fork has no `THREADPRIVATE` variable and
needs no such option.

So with both sides at `-O3` the source of the fork is 2.4 to 3.0 times as
fast as that of upstream, and against upstream as it builds itself 3.3 to
4.0 times.

Where the difference comes from: about a third of the run time of upstream
goes into subnormal numbers. The DIA multiplies three energy densities, and
the product is often below the smallest normal number; the processor
computes many times slower with such numbers. The fork lets them become
zero. Upstream built with the Intel compiler does not have this slowness,
because that compiler does the same by default, so against such a build the
factor is smaller: about 2 on one core (next section). The rest is work
taken out of the sweep that gave the same result every time; the commit
messages of 13 to 15 November 2026 describe each step.

## With the Intel compiler

Measured on 15 November 2026 at commit `f0ab262`, whose source is that of
`2466aa4`, with Intel ifx 2026.2.0 and GNU Fortran 16.2.0. This one
measurement was made under WSL2, because ifx is installed for Linux only.
WSL does not tell which kind of core a run gets, so these times compare the
builds with each other and do not belong beside the Windows times of the
other sections. Voordelta, five runs per build in turn on the same CPU
numbers; the table gives the median and, in brackets, the fastest and the
slowest run. The laptop was in use (load 2 to 4).

| Source | Compiler and flags | One core, serial build | Four threads, OpenMP build |
|---|---|---:|---:|
| Fork | gfortran `-O3` | 9.80 s (9.61 to 10.01) | 3.84 s (3.40 to 4.33) |
| Fork | ifx `-O3 -fp-model precise` | 10.39 s (9.96 to 10.48) | 4.20 s (3.49 to 4.77) |
| Upstream | ifx, its own flags (`-O2`) | 20.11 s (19.66 to 20.66) | 7.21 s (6.67 to 7.97) |
| Upstream | ifx `-O3` | 20.83 s (19.96 to 21.28) | 6.53 s (6.02 to 6.81) |
| Upstream | gfortran `-O3` | 27.91 s (27.71 to 28.82) | 10.31 s (9.97 to 11.88) |

What the table says:

- **The Intel compiler does not make the fork faster.** The fork takes 6%
  longer with ifx on one core, and 9% longer on four threads, where the
  spread of the runs is larger than that difference.
- **It does make upstream faster,** 1.3 to 1.4 times on one core and 1.4 to
  1.6 times on four threads. A program built with ifx starts with abrupt
  underflow, so upstream does not pay for the subnormal numbers there. With
  gfortran the fork sets that mode itself, and has nothing left to gain.
- **With ifx on both sides the fork is 1.9 to 2.0 times as fast as
  upstream** on one core and 1.6 to 1.7 times on four threads; with
  gfortran on both sides, in the same series, 2.8 and 2.7 times. The
  difference between those factors is the subnormal numbers; what is left
  is the work taken out of the sweep.
- **The fastest build of each:** the fork with gfortran against upstream
  with ifx is 2.1 times as fast on one core and 1.7 times on four threads.

Every run took the same number of iterations. The two gfortran builds give
the same Hsig file byte for byte. The ifx builds do not: the fork with ifx
differs from the fork with gfortran at 872 of the 9072 wet points, by up to
1.7 mm (rms 0.08 mm), and upstream with ifx by up to 2.1 mm, with the same
mean Hsig to five decimals. That is the other mathematical library and the
order of products (doc/analysis-tools.md, "Why compilers give other last digits"). The
fork with ifx gives the same file on one core and on four threads.

[`intel/`](intel/) holds the two scripts and the times
([`intel/times.csv`](intel/times.csv)).

## The fork now against the fork before this work

Voordelta, five runs per build in turn (`e68e9be` / `2466aa4`):

| Workers | Serial build | OpenMP | MPI |
|---:|---:|---:|---:|
| 1 | 23.04 / 11.07 s = 2.08x | 23.90 / 11.06 s = 2.16x | 25.61 / 11.50 s = 2.23x |
| 2 | | 13.68 / 6.70 s = 2.04x | 16.66 / 7.70 s = 2.16x |
| 4 | | 7.79 / 4.22 s = 1.84x | 9.79 / 4.30 s = 2.28x |
| 6 | | 6.54 / 3.26 s = 2.00x | 7.96 / 3.40 s = 2.34x |

Other routes, OpenMP builds on one and on four threads (medians of two to
five runs per build in turn):

| Deck | 1 thread | 4 threads |
|---|---:|---:|
| so-rp physics on a small grid (`windows/decks/sorp_physics`) | 4.59 / 1.76 s = 2.61x | 1.37 / 0.64 s = 2.13x |
| nonstationary, regular grid (`examples/nonstationary/regular`) | 2.20 / 0.77 s = 2.86x | 0.94 / 0.44 s = 2.17x |
| nonstationary, S&L scheme with a current (`windows/decks/nonstat_sandl`) | 3.73 / 1.43 s = 2.61x | 1.40 / 0.68 s = 2.05x |
| ST6, a 1D deck (`examples/source_terms_st6`) | 4.30 / 2.56 s = 1.68x | 4.41 / 2.54 s = 1.74x |
| strong current (`windows/decks/current_strong`) | 0.46 / 0.27 s = 1.68x | 0.27 / 0.16 s = 1.71x |
| obstacles (`windows/decks/obstacle`) | 0.36 / 0.20 s = 1.76x | too short to time |
| `examples/testmodels/sphys` | 10.68 / 4.37 s = 2.45x | 3.23 / 1.57 s = 2.06x |
| `examples/testmodels/slope` | 26.59 / 10.71 s = 2.48x | 8.16 / 4.19 s = 1.94x |
| unstructured Voordelta (`examples/voordelta_unstructured`, 114,426 vertices) | 198.1 / 99.5 s = 1.99x | 93.1 / 49.7 s = 1.87x |

The two commits give the same output on these decks, except where they are
meant to differ: the test-point source spectra of ST6 (abrupt underflow)
and the deck with a current (BF-71).

## Work taken out on 17 and 18 November 2026

Four commits after `4ea92ec` take more work out of every visit to a grid
point. The first three give the same output as before, byte for byte. The
fourth changes the last bits of a deck with `TRIAD DCTA NONC` on a full
circle of directions, and nothing else.

- **`dc27d92`, the sweep.** `SORDUP` forms the transport terms of several
  directions at once. `SPROSD` writes the refraction velocity as one
  coefficient and two gradients per frequency. `SINTGRL` takes the squared
  `sinh` and `tanh` of wave number times depth from the cache of the
  dispersion relation when the depth is fixed, and keeps its thirteen
  temporary arrays in the workspace of the thread. `SWPSEL` no longer
  scans every frequency for the range of a direction when there is no
  current. `RESCALE` looks for a negative bin before it sums.
- **`510d38a`, the budget.** At every visit SWAN cleared the coefficients
  from which it sums the dissipation, redistribution and transport for
  output: 31 spectra. It now clears only what the output of the deck
  reads. For a deck that asks for the dissipation alone, as the
  operational so-rp deck does, that is 9 spectra; for a deck without
  such output 7 fewer than before.
- **`4ffe8af`, the DCTA triads.** The collinear form takes each pair of
  frequencies once for all directions. The non-collinear form skips a
  pair when none of its terms can pass the energy threshold that the
  terms are tested against anyway. `FAC3WW` works out the weights of a
  pair once, and not at every grid point.
- **`0ec1db1`, the rotation in the non-collinear DCTA.** For every pair of
  frequencies the non-collinear form goes through all pairs of directions,
  and for each it worked out where the third direction of the triad lies
  and how strongly the three act on each other. On a full circle the
  directions are evenly spaced all the way round, so that depends only on
  the angle between the two directions. It is now worked out once for
  every such angle and looked up for every pair. On a sector the loop of
  upstream stays.

The commit messages say why the first three steps leave the numbers as
they were, and what the fourth changes.

### How it was measured

As in "How it was measured" above: under Windows, programs built with
GNU Fortran 16.2.0 of MSYS2 at `-O3`, one thread per performance core on
the logical CPUs 12, 14, 16, 18, 10 and 0, the two programs of a series
in turn, on mains power. A table gives the median of fifteen runs per
build for the OpenMP builds and of seven for the serial builds. The
series ran between 22:20 and 23:20 with nothing else started on the
laptop. Windows showed 0 to 29% load before and after the series; a
program that keeps the laptop awake and Explorer were the busiest
processes. The times on four threads spread most: in most series one or
two of the fifteen runs took one and a half times the median or more.
The median leaves such runs out. The series of the rotation commit ran on
18 November from 08:02, in the same way, with 0 to 19% load.

Voordelta and the small deck with the so-rp physics
(`windows/decks/sorp_physics`, which asks for the dissipation as the
operational deck does) were forced to run eight iterations with
`NPNTS=101` and `MXITST=8`. The two DCTA decks come from
[`dcta_decks.py`](../doc/measurements/dcta_decks.py), which makes them
from the submerged bar example: a non-collinear deck of 37 x 9 points
with 36 directions and 21 frequencies, six iterations, and a collinear
deck of 101 x 13 points with 72 directions and 31 frequencies, twelve
iterations.

In every series all runs of both programs gave the same block files and
the same numbers in the table, at every number of threads. That holds for
the series of the rotation commit as well: on this deck it changes no
printed digit.

### Each commit against the one before

Voordelta, eight iterations, before / after:

| Threads | `4ea92ec` / `dc27d92` | `dc27d92` / `510d38a` | `4ea92ec` / `4ffe8af` |
|---:|---:|---:|---:|
| 1 | 3.576 / 3.223 s | 3.242 / 3.200 s | 3.566 / 3.160 s = 11% less |
| 2 | 2.195 / 1.967 s | 1.969 / 1.950 s | 2.182 / 1.938 s = 11% less |
| 4 | 1.300 / 1.196 s | 1.317 / 1.339 s | 1.363 / 1.214 s = 11% less |
| 6 | 1.090 / 1.019 s | 1.024 / 1.003 s | 1.093 / 1.013 s = 7% less |
| serial build | 3.578 / 3.281 s | 3.260 / 3.180 s | 3.583 / 3.205 s = 11% less |

The small deck with the so-rp physics, eight iterations:

| Threads | `4ea92ec` / `dc27d92` | `dc27d92` / `510d38a` | `4ea92ec` / `4ffe8af` |
|---:|---:|---:|---:|
| 1 | 0.803 / 0.748 s | 0.746 / 0.707 s | 0.801 / 0.698 s = 13% less |
| 2 | 0.528 / 0.486 s | 0.489 / 0.465 s | 0.535 / 0.470 s = 12% less |
| 4 | 0.328 / 0.307 s | 0.285 / 0.296 s | 0.315 / 0.282 s = 10% less |
| 6 | 0.297 / 0.288 s | 0.290 / 0.272 s | 0.295 / 0.261 s = 12% less |
| serial build | 0.811 / 0.777 s | 0.744 / 0.697 s | 0.787 / 0.698 s = 11% less |

The sweep commit takes 6 to 10% off Voordelta and 3 to 8% off the so-rp
deck. The budget commit takes 5 to 6% off the so-rp deck, which asks for
the dissipation, and 1 to 2% off Voordelta, which does not. On four
threads its two medians lie within the spread of the runs; the fastest
runs there were 0.274 / 0.267 s and 1.156 / 1.130 s. The last column
measures the three commits together in one series (the DCTA commit does
not touch these decks).

The DCTA decks, `510d38a` / `4ffe8af`:

| Threads | Non-collinear (`TRIAD DCTA NONCOLL`) | Collinear (`TRIAD DCTA`) |
|---:|---:|---:|
| 1 | 2.216 / 1.719 s = 22% less | 1.514 / 1.366 s = 10% less |
| 2 | 1.338 / 1.040 s = 22% less | 0.951 / 0.854 s = 10% less |
| 4 | 0.839 / 0.669 s = 20% less | 0.550 / 0.503 s = 9% less |
| 6 | 0.778 / 0.617 s = 21% less | 0.461 / 0.431 s = 7% less |
| serial build | 2.269 / 1.716 s = 24% less | 1.558 / 1.442 s = 7% less |

The non-collinear deck again, `4ffe8af` / `0ec1db1` (18 November):

| Threads | Non-collinear (`TRIAD DCTA NONCOLL`) |
|---:|---:|
| 1 | 1.744 / 0.634 s = 2.8 times as fast |
| 2 | 1.016 / 0.408 s = 2.5 times |
| 4 | 0.653 / 0.277 s = 2.4 times |
| 6 | 0.616 / 0.259 s = 2.4 times |
| serial build | 1.738 / 0.638 s = 2.7 times |

Set beside the times of `510d38a` in the table before it, the two DCTA
commits together make this deck 3.0 to 3.6 times as fast. The collinear
deck, and every deck without `TRIAD DCTA NONC` on a full circle, runs the
same code as at `4ffe8af`.

### The fork against upstream again

The whole Voordelta run, each program to its own stop, upstream
(`43e9bbb`) at `-O3` against the fork at `4ffe8af`; five runs per build in
turn. Upstream's OpenMP build has `-fno-ivopts -fno-ipa-cp-clone`, as
above.

| Workers | Upstream `-O3` | Fork `4ffe8af` | Factor | Factor at `2466aa4` |
|---:|---:|---:|---:|---:|
| serial builds | 27.59 s | 9.31 s | 2.96x | 2.75x |
| 1 thread | 29.63 s | 9.18 s | 3.23x | 2.92x |
| 2 threads | 17.29 s | 5.58 s | 3.10x | 2.73x |
| 4 threads | 9.73 s | 3.94 s | 2.47x | 2.50x |
| 6 threads | 6.84 s | 2.67 s | 2.56x | 2.44x |

So with both sides at `-O3` the fork is now 2.5 to 3.2 times as fast as
upstream on this deck. All times are lower than on 15 November, upstream's
too, because the laptop was not in use; compare the factors. On four
threads the runs of the fork lay between 3.19 and 4.13 s, so that factor
is the least certain of the five. Upstream and the fork gave the same
block files and table numbers in every run.

The same whole run for the fork alone, `4ea92ec` / `4ffe8af`: 10.50 /
9.19 s, 6.41 / 5.75 s, 4.25 / 3.87 s and 3.03 / 2.79 s on 1, 2, 4 and 6
threads, and 10.34 / 9.31 s for the serial builds: 8 to 12% less.

### The checks of the output

Each of the four commits passed the serial, OpenMP and MPI test suites,
pytest, the strict gate and the measured upstream-delta gate under Linux
with gfortran 16.2. Beyond the gates, binary hotfiles and every output
file were compared with those of `4ea92ec` at 1, 2, 4 and 6 threads and
with six threads on two CPUs: on Voordelta, on the so-rp physics deck
with each kind of budget output and with turbulence, mud and sea ice
switched on, on an unstructured deck, on decks with a strong current, an
obstacle and the S&L scheme, and on ten DCTA decks (collinear and
non-collinear, on a full circle, a sector and with a current). For the
first three commits all were the same byte for byte.

The rotation commit was compared with `4ffe8af` in the same way. The
non-collinear decks on a sector, with and without a current, and the
collinear deck are the same byte for byte, and on a full circle the
output is the same at 1, 2, 4 and 6 threads and with six threads on two
CPUs. On the full circle it differs from `4ffe8af`, and so from upstream,
in the last bits: in the binary hotfile of the non-collinear deck above
about two thirds of the action densities differ, after 6 iterations and
after 40 alike. The largest difference is 9.3E-13 on values up to 5.5E-6,
the median relative difference is 1E-6, and single values six orders
below the largest differ by up to 10%. The block file of Hs, the table
and the spectra are equal; with a current added, one printed directional
spread differs by 0.1 degree. Two example decks now run the non-collinear
form in the test suite, `triad_dcta_nonc` on the full circle and
`triad_dcta_nonc_sector` on a sector: against upstream the first differs
in one printed digit of the test-point source terms, and the second is
equal in every file. The delta inventory records that as a deliberate
difference, beside abrupt underflow.

### What was tried and did not go in

- **Factoring the group velocity out of `SORDUP`.** With no current or
  diffraction the propagation velocities are `c_g*cos(theta)` and
  `c_g*sin(theta)`, so the direction can be projected once per point and
  reused at each frequency. That saves multiplications and loads and
  changes where the results are rounded. In a test build of an earlier
  state of the sweep commit (the
  [patch](../doc/measurements/sordup_group_projection.patch) applies to
  `dc27d92`), five runs on the eight-iteration Voordelta deck gave 3.373 /
  3.335 s on one thread and 1.223 / 1.278 s on four: a small gain on one
  core, and a higher median on four. The printed Hsig changed by up to 1 mm over
  9072 wet points on Voordelta (rms 0.015 mm) and over 1071 wet points
  on the small deck (rms 0.031 mm). Not taken.
- **Sharing the refraction coefficients between neighbouring directions
  in `STRSD`, and multiplying by a stored reciprocal in the Thomas
  solver.** Short series showed no consistent gain for the first; the
  second moved the printed Hsig by up to 1 mm. Both were timed while
  another job ran on the laptop, so they have no numbers here.

### Where the time goes now

A profile of the serial build of `4ffe8af` on the so-rp physics deck
(twelve iterations; `perf` under WSL, which samples the program counter
and tells nothing about the kind of core): the DIA 11%, clearing memory
10%, `STRSD` 10%, `ADDDIS` 8%, the transport loop of `SORDUP` 7%,
`SPROXY` 6%, `PHILIM` 4% and `SINTGRL` 4%. Before `510d38a` clearing
memory took 17%. `ADDDIS` is bound by its sums: it adds the terms of all
bins one after the other, and that order fixes the last bit.

## Work taken out on 21 November 2026

Commit `eac0131`, after `51fa9a9`, takes more work out of a run, in three
parts. The first two give the same output as before, byte for byte. The
third changes the last digits of a run with ST6, and nothing else.

- **Each visit to a grid point.** `PHILIM` steps over the
  directions of the sweep instead of asking for every direction of the
  circle whether it belongs to the sweep. `SPROXY` works out the
  propagation velocities at the upwave points of the stencil for the bins
  of the sweep alone; at the grid point itself it still works them out for
  all bins, because `SWPSEL`, `SPROSD`, `DSPHER`, `STRSSB` and the
  obstacles read them there. The matrix is cleared once per visit where it
  was cleared twice, and off-diagonals that the run never fills are not
  cleared at all.
- **Unstructured grids.** A vertex is updated once for every
  cell around it. `SwanSweepSel` no longer works out the directions of the
  sweep again for every frequency when there is no current.
  `SwanTranspAc` clears only the part of the matrix and of the budgets
  that will be read. The wave number, the group velocity and the
  velocities of the vertex itself are worked out once for the vertex
  instead of once for every cell, and those of the two other vertices only
  for the directions of the sweep. The threads share the clearing at the
  start of an iteration.
- **Three sums of ST6.** `CALC_SDS` keeps a running sum where
  it integrated from the first frequency again for every frequency.
  `CALC_LFACTOR` sums the wind stress over the directions once, so that
  `CALC_TAU_TOTAL`, which the search for the stress calls about ten times
  at each visit, only sums over the frequencies. `SSWELL_ZIEGER` works out
  the directional narrowness for one frequency at a time. The terms are
  added in another order than in upstream, so the rounding differs.

The commit also adds an example deck in spherical coordinates, a path that
no deck or test reached.

### How it was measured

As in "How it was measured" above: under Windows, programs built with GNU
Fortran 16.2.0 of MSYS2 at `-O3`, one thread per performance core on the
logical CPUs 12, 14, 16, 18, 10 and 0, the two programs of a series in
turn, on mains power. The programs were built from the source of `eac0131`
and of `51fa9a9` (whose Fortran sources are those of `0ec1db1`). A table
gives the median of fifteen runs per build for the OpenMP builds and of
seven for the serial builds. The series ran between 18:17 and 18:47;
Windows showed 0 to 16% load before and after each series. Other work had
run on the laptop until shortly before, so the machine was less quiet than
on 17 November, and a difference of 1 or 2% between two medians says
little here.

Voordelta and the small deck with the so-rp physics are those of 17
November, forced to eight iterations. The unstructured deck is the
unstructured Voordelta example on a mesh of 500 m
(`generate_mesh.py --spacing 500`: 18,471 vertices), also forced to eight
iterations. The ST6 deck is `examples/source_terms_st6` as it is; it is
one-dimensional, so it has one row and the number of threads does not
matter.
[`windows/sweep_2026_11_21.ps1`](windows/sweep_2026_11_21.ps1) is the
script of the series and
[`windows/results/series-2026-11-21.json`](windows/results/series-2026-11-21.json)
has every run.

In every series of the first two commits all runs of both programs gave
the same block files and the same numbers in the table, at every number
of threads.

### Before and after

`51fa9a9` / `eac0131`:

| Threads | Voordelta | so-rp physics | Unstructured |
|---:|---:|---:|---:|
| 1 | 3.090 / 2.935 s = 5% less | 0.678 / 0.640 s = 6% less | 6.593 / 4.840 s = 27% less |
| 2 | 1.930 / 1.833 s = 5% less | 0.422 / 0.426 s | 6.191 / 4.616 s = 25% less |
| 4 | 1.134 / 1.072 s = 5% less | 0.273 / 0.268 s = 2% less | 3.604 / 2.705 s = 25% less |
| 6 | 0.936 / 0.905 s = 3% less | 0.231 / 0.232 s | 2.705 / 2.117 s = 22% less |
| serial build | 3.111 / 2.947 s = 5% less | 0.665 / 0.627 s = 6% less | 6.462 / 4.720 s = 27% less |

The ST6 deck: 2.238 / 1.673 s for the serial builds and 2.211 / 1.634 s
for the OpenMP builds on one thread, 25 and 26% less.

On a structured grid the gain is 5% on Voordelta and, on one thread, 6% on
the so-rp deck. On two to six threads the runs of the so-rp deck take a
quarter to half a second and their medians lie within the spread of the
runs: no gain shows there. On an unstructured grid a run takes a quarter
less time at every number of threads. Neither program gets much faster
from one thread to two on the unstructured deck (6.6 to 6.2 s and 4.8 to
4.6 s); that is as it was.

### Where it comes from

A profile under WSL (`perf` on the OpenMP builds with one thread, two runs
each; it samples the program counter and tells nothing about the kind of
core) gives the share of each routine in the run time of `51fa9a9`, and
what is left of it at `eac0131`:

| Share of the time of `51fa9a9` | Voordelta | Unstructured |
|---|---:|---:|
| the limiter (`PHILIM`) | 6.9% → 4.0% | 5.4% → 2.6% |
| the propagation velocities (`SPROXY`, `SwanPropvelX`) | 6.6% → 4.6% | 4.8% → 1.9% |
| clearing memory | 5.3% → 3.1% | 12.6% → 3.2% |
| choosing the sweep (`SwanSweepSel`) | | 11.3% → 2.3% |
| `SwanTranspX` | | 5.4% → 3.7% |
| `SwanCompUnstruc` itself | | 4.6% → 2.5% |
| the whole run | 6% less | 28% less |

Counting instructions (callgrind) ranks this work differently, and wrongly.
On Voordelta clearing memory was 16% of the instructions and 5% of the
time, and the limiter 3% of the instructions and 7% of the time: a clear
is a few fast instructions per cache line, and the limiter is a test per
bin that mostly says no. An instruction count compares two forms of the
same loop well; it does not say where the time goes.

### The fork against upstream again

The same decks for upstream (`43e9bbb`, at `-O3`; its OpenMP build with
`-fno-ivopts -fno-ipa-cp-clone`, as above) and for the fork as it was
pushed on 13 November (`e68e9be`), on 16 November (`4ea92ec`) and on 18
November (`51fa9a9`), each in a series of its own against `51fa9a9`,
between 18:48 and 19:19 on the same day: nine runs per build, five on the
unstructured deck and seven on the ST6 deck. All are OpenMP builds.

Voordelta, eight iterations:

| Threads | Upstream | `e68e9be` | `4ea92ec` | `51fa9a9` | `eac0131` | Upstream / `eac0131` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 9.212 s | 7.145 s | 3.531 s | 3.090 s | 2.935 s | 3.1 times |
| 2 | 5.367 s | 4.147 s | 2.223 s | 1.930 s | 1.833 s | 2.9 times |
| 4 | 2.847 s | 2.249 s | 1.263 s | 1.134 s | 1.072 s | 2.7 times |
| 6 | 2.082 s | 1.662 s | 1.016 s | 0.936 s | 0.905 s | 2.3 times |

The so-rp physics deck, eight iterations:

| Threads | Upstream | `e68e9be` | `4ea92ec` | `51fa9a9` | `eac0131` | Upstream / `eac0131` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2.197 s | 1.810 s | 0.779 s | 0.678 s | 0.640 s | 3.4 times |
| 2 | 1.290 s | 1.053 s | 0.511 s | 0.422 s | 0.426 s | 3.0 times |
| 4 | 0.695 s | 0.582 s | 0.305 s | 0.273 s | 0.268 s | 2.6 times |
| 6 | 0.571 s | 0.518 s | 0.275 s | 0.231 s | 0.232 s | 2.5 times |

The unstructured deck, eight iterations:

| Threads | Upstream | `e68e9be` | `4ea92ec` | `51fa9a9` | `eac0131` | Upstream / `eac0131` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 20.08 s | 13.18 s | 6.980 s | 6.593 s | 4.840 s | 4.1 times |
| 2 | 18.70 s | 12.08 s | 6.564 s | 6.191 s | 4.616 s | 4.1 times |
| 4 | 12.58 s | 6.946 s | 3.876 s | 3.604 s | 2.705 s | 4.6 times |
| 6 | 10.17 s | 5.082 s | 2.988 s | 2.705 s | 2.117 s | 4.8 times |

The ST6 deck, one thread: upstream 4.345 s, `e68e9be` 4.044 s, `4ea92ec`
2.390 s, `51fa9a9` 2.211 s, `eac0131` 1.634 s: 2.7 times as fast as
upstream.

The times of `51fa9a9` and `eac0131` are those of the table above; in the
three series of this table `51fa9a9` took 3.07 to 3.09 s on Voordelta on
one thread and 6.51 to 6.61 s on the unstructured deck, so the series can
be set side by side. The large step is the one between `e68e9be` and
`4ea92ec` (abrupt underflow and the work of 13 to 15 November, above).
Upstream and the fork gave the same block files and table numbers on
Voordelta; on the other three decks their output differs through the bug
fixes and the deliberate differences that the delta inventory lists.

### The checks of the output

Each of the two commits that keep the output was built on its own and
compared with `51fa9a9` by
[`compare_builds.py`](../doc/measurements/compare_builds.py): every output
file of the example decks and of 51 small decks, with the serial build
and with OpenMP on one, two and four threads. For each of them all 96 decks were the same; the three
exact-quadruplet decks and the unstructured Voordelta example on its own
mesh were left out there. The final state was compared on all 100 decks,
those four among them, and differs on the ST6 deck alone. Ninety repeated
runs of the final state with two and six threads on two or three CPUs, on
a structured, an unstructured and a spherical deck, with and without a
current, all gave the output of the serial build of `51fa9a9`. The final
state passed the serial, OpenMP and MPI test suites, pytest, the strict
gate and the measured upstream-delta gate under Linux with gfortran 16.2.

The ST6 commit changes the output of a run with ST6 and of nothing else.
On `st6_testpoints` the table and the test-point spectra are the same in
every printed digit after 1, 2, 5 and 10 iterations; after 20 iterations
four numbers of the table differ in their last digit; at the end of the
deck, after 50 iterations of an iteration that does not settle, Hsig
differs by up to 2.0 mm and Tm01 by up to 0.0006 s. The output is the
same with the serial build and with OpenMP on four threads. The delta
inventory records it as the third deliberate difference with upstream.

### What was tried and did not go in

A first form of this work (`268fcaf`, on no branch that was merged) did
more. On the decks above it is 3% faster than `eac0131` on Voordelta, no
faster on the so-rp deck and 5 to 7% faster on the unstructured deck
(2.940 / 2.846 s, 0.637 / 0.633 s and 4.851 / 4.568 s on one thread). What
it did beyond `eac0131`, with the share of the run time of Voordelta that
the profile gives it:

- **Filling the velocities of the grid point itself for the sweep alone**
  (1% of the time). `DSPHER` reads them for all bins, so in spherical
  coordinates the output was wrong and changed with the number of
  threads; `examples/spherical` now shows that. Every routine that reads
  those velocities would have to be kept on a list by hand.
- **`STRSD` and `SWSNL2` written without branches**, with the choice
  between two reals made on their bit patterns. `STRSD` took 0.6% less of
  the time on Voordelta and 1.0% more on the unstructured deck; `SWSNL2`
  0.1 and 0.2% more.
- **`SINTGRL` in one loop, a copy of part of the old spectrum in
  `SOLPRE`, and the transport loop of `SORDUP` in two forms.** 0.0 to
  0.3% each. `ADDDIS` in two forms ran no fewer instructions on a deck
  with the dissipation as output, and more on the ST6 deck.
- **A table of sinh(2kd).** It is only read with a current; there it took
  0.5% off the instructions and changed the last digits of the output,
  because the stored value is rounded differently from the one worked out
  in place.
- **`SwanPropvelS` without clearing its two spectra at every cell.** 2.6%
  of the time of the unstructured deck. It rests on which bins the
  routines after it read; the first form cleared them after all in
  spherical coordinates and with the limiter on c_theta.
- **Another way of waiting for the row before in the OpenMP sweep**: a
  counter per row instead of a flag per grid point
  ([`windows/row_counter.patch`](windows/row_counter.patch)). Timed on its
  own against the flag (the two `p1-p2` series of the results): 2.997 /
  3.011 s, 1.854 / 1.832 s, 1.092 / 1.090 s and 0.911 / 0.913 s on
  Voordelta on 1, 2, 4 and 6 threads, and no gain on the so-rp deck
  either. The counter assumes that the rows of the sweep run along y,
  which the MPI layout does not always do.

## The whole round again on 21 November 2026

After the commits of this day the tables of the first sections were
measured again: the fork against upstream with a serial, an OpenMP and an
MPI build, the other routes, and the operational so-rp deck. The fork is
built from the source of `eac0131`; "before" is `51fa9a9`.

### How it was measured

As in the first section: under Windows, GNU Fortran 16.2.0 of MSYS2, one
worker per performance core on the logical CPUs 12, 14, 16, 18, 10 and 0,
the two programs of a series in turn, on mains power. Upstream is
`43e9bbb` in four builds: as it builds itself (`-O`) and at `-O3`, each
with OpenMP (with `-fno-ivopts`, and at `-O3` also `-fno-ipa-cp-clone`, as
above) and with MPI. Upstream's CMake does not apply the MPI switch to the
source, so `switch.pl -dos -cvis -mpi` was applied by hand in a copy.

The laptop was in use: a browser and the editor ran, and Windows showed 0
to 18% load before and after the series. That shows in the runs. The runs
on one worker and the MPI runs mostly lie within 3% of each other. The
OpenMP runs on two to six threads do not: now and then a run took 30 to
40% longer than the others, and a run of less than a second sometimes
several times as long. So the series on four and six OpenMP threads ran a
second time with more runs (22:32 to 23:02, after the first pass of 21:12
to 22:31), and their numbers below are the median of all runs of both
passes. The second pass was no quieter. Where the spread is large the
table gives the fastest and the slowest run as well; something else on the
machine can only make a run longer.

In every series all runs of both programs gave the same block files and
the same numbers in the table.

[`windows/full_round_2026_11_21.ps1`](windows/full_round_2026_11_21.ps1)
and
[`windows/full_round_2026_11_21_second_pass.ps1`](windows/full_round_2026_11_21_second_pass.ps1)
are the scripts,
[`windows/build_full_round.cmd`](windows/build_full_round.cmd) has the
builds of upstream, and
[`windows/results/full-round-2026-11-21.json`](windows/results/full-round-2026-11-21.json)
and
[`windows/results/full-round-2026-11-21-second-pass.json`](windows/results/full-round-2026-11-21-second-pass.json)
have every run.

### The fork against upstream, Voordelta

The whole run of `examples/voordelta`, each program to its own stop.

One core, both programs built without OpenMP or MPI (three runs per build
for upstream's default build, five for `-O3`):

| Upstream build | Upstream | Fork | Fork vs upstream | On 15 November |
|---|---:|---:|---:|---:|
| default (`-O`) | 38.77 s | 8.39 s | 4.62x | 3.89x |
| `-O3` | 26.86 s | 8.49 s | 3.16x | 2.75x |

OpenMP threads (default build: three runs, eight on six threads; `-O3`:
five runs, fourteen on four and on six threads):

| Workers | Upstream default | Fork | Factor | Upstream `-O3` | Fork | Factor |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 41.26 s | 8.32 s | 4.96x | 28.95 s | 8.28 s | 3.50x |
| 2 | 24.83 s | 5.48 s | 4.53x | 17.23 s | 5.49 s | 3.14x |
| 4 | 12.56 s | 3.12 s | 4.02x | 9.62 s | 3.28 s | 2.93x |
| 6 | 10.91 s | 3.08 s | 3.54x | 7.88 s | 3.02 s | 2.61x |

MPI processes (MS-MPI 10.1; three runs for the default build, five for
`-O3`):

| Workers | Upstream default | Fork | Factor | Upstream `-O3` | Fork | Factor |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 40.78 s | 8.58 s | 4.75x | 28.87 s | 8.58 s | 3.37x |
| 2 | 24.70 s | 5.29 s | 4.67x | 17.75 s | 5.28 s | 3.36x |
| 4 | 14.34 s | 3.11 s | 4.61x | 10.39 s | 3.17 s | 3.27x |
| 6 | 11.21 s | 2.48 s | 4.53x | 8.18 s | 2.51 s | 3.26x |

So with both sides at `-O3` the fork is now 3.2 times as fast as upstream
on one core, 3.3 to 3.4 times with MPI and 2.6 to 3.5 times with OpenMP;
on 15 November that was 2.4 to 3.0 times. Against upstream as it builds
itself it is 3.5 to 5.0 times as fast, where it was 3.3 to 4.0 times.

The two OpenMP factors on four and six threads at `-O3` are the least
certain. On six threads the fourteen runs of the fork lay between 2.71
and 4.36 s and those of upstream between 6.85 and 9.36 s; on four threads
between 3.01 and 4.40 s and between 9.05 and 11.82 s. With MPI the six
processes took 2.45 to 2.65 s in every run of the fork. On 17 November,
with the laptop not in use, the fork at `4ffe8af` took 2.67 s on six
OpenMP threads, so the 3.0 s of this table is the machine of this evening
and not a loss in the program.

### Before and after, the whole run

Voordelta, `51fa9a9` / `eac0131`, five runs per build in turn (fourteen
for OpenMP on two, four and six threads):

| Workers | Serial build | OpenMP | MPI |
|---:|---:|---:|---:|
| 1 | 8.92 / 8.30 s = 7% less | 8.78 / 8.29 s = 6% less | 9.13 / 8.65 s = 5% less |
| 2 | | 5.75 / 5.62 s | 5.63 / 5.29 s = 6% less |
| 4 | | 3.32 / 3.15 s = 5% less | 3.31 / 3.13 s = 5% less |
| 6 | | 2.94 / 3.00 s | 2.59 / 2.49 s = 4% less |

The OpenMP runs on two threads lay between 5.1 and 9.2 s for both
programs and those on six threads between 2.5 and 4.1 s, so those two
cells show no difference either way; their fastest runs are 5.25 / 5.10 s
and 2.68 / 2.53 s. Everywhere else the whole run takes 4 to 7% less time,
as the eight iterations of "Before and after" above did.

### Other routes

OpenMP builds, `51fa9a9` / `eac0131`. On one thread the median of three
to five runs (two for the unstructured deck). On four threads the six
short decks ran 5 to 20 times and their runs spread by a factor of two to
six, so for them the table gives the fastest run of each program; for
`slope` and the unstructured deck it gives the median of three and of two
runs, which lay within 9% and 3% of each other.

| Deck | 1 thread | 4 threads |
|---|---:|---:|
| so-rp physics on a small grid (`windows/decks/sorp_physics`) | 1.34 / 1.24 s = 8% less | 0.48 / 0.45 s |
| nonstationary, regular grid (`examples/nonstationary/regular`) | 0.60 / 0.57 s = 5% less | 0.32 / 0.31 s |
| nonstationary, S&L scheme with a current (`windows/decks/nonstat_sandl`) | 1.18 / 1.17 s | 0.53 / 0.54 s |
| strong current (`windows/decks/current_strong`) | 0.25 / 0.24 s | 0.13 / 0.13 s |
| obstacles (`windows/decks/obstacle`) | 0.16 / 0.15 s = 4% less | 0.09 / 0.09 s |
| `examples/testmodels/sphys` | 3.23 / 3.00 s = 7% less | 1.07 / 1.02 s |
| `examples/testmodels/slope` | 8.41 / 7.90 s = 6% less | 3.04 / 2.89 s = 5% less |
| unstructured Voordelta (`examples/voordelta_unstructured`, 114,426 vertices) | 85.47 / 62.14 s = 27% less | 44.85 / 33.66 s = 25% less |

These are the decks of the table of 15 November, without the ST6 deck,
which is in "Before and after" above. Against the times of `2466aa4` in
that table the fork now takes 11 to 38% less on one thread (the deck with
a strong current 11%, the unstructured deck 38%); those times are of
another day on a busier machine, so that comparison is rough.

### The operational so-rp deck

The corrected template at the reference condition (20 m/s from 310°, NAP
+3.00 m, barrier open), each run to the deck's own stop, OpenMP builds,
`51fa9a9` / `eac0131`:

| Threads | Runs per build | `51fa9a9` | `eac0131` | |
|---:|---:|---:|---:|---:|
| 1 | 1 | 209.8 s | 193.1 s | 8% less |
| 2 | 1 | 131.5 s | 123.2 s | 6% less |
| 4 | 6 | 79.6 s (77.0 to 82.7) | 76.7 s (72.6 to 111.2) | 4% less |
| 6 | 5 | 102.2 s (88.1 to 108.7) | 85.8 s (67.4 to 104.5) | |

Both programs gave the same Hsig field, the same spectra and the same
table in every run.

On six threads this run was no faster than on four: two of the five runs
of `eac0131` (67.4 and 71.9 s) are below its four-thread times, the other
three took longer, and every run of `51fa9a9` took longer than on four
threads. That holds for both programs, so it is not something these
commits did. It was not looked into. Two things that may play a part: a
run of more than a minute on all six performance cores runs into the
power limit of the laptop, and with six threads there is no performance
core left for the other programs on the machine, so they share a core
with a thread of the run, and in the row pipeline one slow thread holds
up all of them. Until it is measured on a quiet machine, the six-thread
times of this deck say nothing about the program.

## Scaling with the number of threads

On six threads the fork takes 3.0 to 3.4 s for Voordelta where one thread
takes 11: a factor of 3.4, not six. Three things were measured to see
where the rest goes (commit `2466aa4`).

**The hardware itself.** N independent serial runs at the same time, each
on its own performance core, take longer per run than one run alone: 11.7 s
alone (11.6 to 12.1 s), a median of 13.0 s with two and with four at a
time, and 13.8 s with six (three repetitions; with six at a time the runs
spread from 12.4 to 16.6 s). The clock frequency drops and the cores share
memory. That is 12 to 18% that no schedule can win back.

**Waiting.** A build with timers around the two places where a thread
waits (`windows/p1_probe.patch`; the timers only run while a thread waits)
gives, for one of three runs:

| Threads | Time in the parallel region | Waiting for the row before, per thread | Computing, all threads together |
|---:|---:|---:|---:|
| 1 | 11.20 s | 0 | 10.98 s |
| 2 | 7.04 s | 0.26 to 0.39 s (5%) | 13.04 s (+19%) |
| 4 | 4.37 s | 0.44 to 0.57 s (12%) | 14.71 s (+34%) |
| 6 | 3.02 s | 0.29 to 0.40 s (11%) | 15.31 s (+39%) |

The sweep is a pipeline of grid rows: every row waits, point by point, for
the row before it. A thread waits a tenth of the time on four and six
threads. The part of the run that only one thread does is 0.003 s.

**The same work costs more.** The last column is the time the threads spend
computing. It grows by 19 to 39%, more than the 12 to 18% of the hardware
alone. Reading rows that another core has just written explains a part of
the difference, a quarter to a third (see the trial below); the rest was
not traced.

So of the factor of 1.8 that is missing on six threads, the hardware takes
about 1.2, the dearer computing about 1.2 and the waiting about 1.1; the
rest is the part of an iteration outside the sweep. MPI, which gives every
process a strip of the grid, scales the same (11.5 s on one process, 3.4 s
on six).

**A trial with another schedule: no gain.** In the pipeline neighbouring
rows belong to different threads, so every row reads a row that another
core wrote. In a trial each thread got one band of neighbouring rows
instead, with about the same number of wet points in every band, and went
through it column by column; a band may compute a column once the band
before it has finished that column (`windows/band_schedule.patch`, on
`89d4af9`, whose source is that of `2466aa4`). Output was byte for byte that
of the pipeline on seven decks at 1, 2, 4 and 6 threads, and in every timed
run. Medians of seven runs in turn, the band schedule against the
pipeline:

| Deck | 1 thread | 2 threads | 4 threads | 6 threads |
|---|---:|---:|---:|---:|
| Voordelta | 10.87 against 10.71 s | 6.71 against 6.62 s | 4.16 against 3.83 s (9% slower) | 3.35 against 3.09 s (8% slower) |
| so-rp physics, small grid | 1.65 against 1.66 s | 1.07 against 1.09 s | 0.60 against 0.59 s | 0.55 against 0.50 s (10% slower) |
| `slope` | 10.18 against 10.31 s | 6.38 against 6.46 s | 3.51 against 3.55 s | 2.68 against 2.64 s |

The timers show why. With bands the threads together compute 6% less on
four threads and 8% less on six (13.4 s against 14.6 s in these runs), so
the reads from other cores do cost something. But the waiting grows from
9 to 14% of the sweep on four threads and from 11 to 18% on six, and the
first bands are done early and wait 0.4 s per thread at the end of each
sweep. Half the Voordelta grid is dry, and the dry part lies elsewhere in
every band, so at one column a band waits for the band before it and at
another the next band waits for it. The pipeline deals the rows out one by
one and does not have that. On `slope`, where every point is wet, the two
schedules take the same time: taking away nearly all reads of a row from
another core gains nothing there. Bands of two rows dealt out in turn were
within 4% of the pipeline at every thread count, faster and slower (five
runs). The pipeline stays.

A thread on an efficiency core (logical CPU 4) takes 1.3 times as long as on
a performance core (medians of six runs in turn: 15.9 s against 12.1 s). In
the pipeline the slowest thread sets the pace, which is why a seventh
worker does not help.

## Build variants

All with the fork at `2466aa4`; the output is byte-identical in every pair.

**AVX2.** The portable Release build against `-DSWAN_NATIVE=ON`
(`-march=native -ffp-contract=off`) and against `-march=x86-64-v3
-ffp-contract=off`, OpenMP, five runs per build in turn (seven for the
small deck):

| Deck | Threads | Portable | `SWAN_NATIVE` | Portable | `x86-64-v3` |
|---|---:|---:|---:|---:|---:|
| Voordelta | 1 | 10.55 s | 10.64 s | 10.96 s | 10.74 s |
| Voordelta | 4 | 3.87 s | 3.76 s | 3.85 s | 3.82 s |
| so-rp physics | 1 | 1.62 s | 1.61 s | 1.66 s | 1.64 s |
| so-rp physics | 4 | 0.57 s | 0.57 s | 0.58 s | 0.61 s |

Nothing above the spread of the measurement. The portable build is the one
to use and to hand out.

**Profile-guided optimisation.** A serial build with `-fprofile-generate`
ran Voordelta and the so-rp physics deck once; a second build used that
profile (`-fprofile-use -fprofile-correction`). Against the plain serial
build, on one core:

| Deck | Plain | With the profile | |
|---|---:|---:|---:|
| Voordelta (trained on) | 10.92 s | 9.94 s | 10% faster |
| so-rp physics (trained on) | 1.65 s | 1.65 s | no difference |
| `examples/testmodels/slope` (not trained on) | 11.82 s | 11.04 s | 7% faster |

A gain of nothing to a tenth, for a build in two steps with training runs
in between. It is not part of the build; `windows/build.cmd` and
`windows/pgo_train.cmd` show how it was done.

**The balance residual** (`NUMERIC ... RESIDUAL 0`, off by default), seven
rounds on Voordelta: 11.66 s to 11.99 s on one thread (3.1%), 4.01 s to
4.25 s on four (8.3%; the rounds spread from one to twelve percent). The
answer is the same with and without it.

## Forms of the DIA that change the answer

Not adopted, only timed. `QUADRUPLET 2` is the default (the DIA at every
sweep, explicit); `QUADRUPLET 3` computes the DIA once per iteration;
`QUADRUPLET 1` is the semi-implicit form. Every run stops on the criterion
of its deck, after the same number of iterations or one fewer (Voordelta
24, 24 and 23; the so-rp physics deck 17). Medians of
five runs (seven for the small deck), the fork alone:

| Deck | Threads | `QUADRUPLET 2` | `QUADRUPLET 3` | `QUADRUPLET 1` |
|---|---:|---:|---:|---:|
| Voordelta | 1 | 11.94 s | 12.18 s | 16.12 s |
| Voordelta | 4 | 4.25 s | 4.24 s | 5.70 s |
| so-rp physics | 1 | 1.74 s | 1.80 s | 2.36 s |
| so-rp physics | 4 | 0.62 s | 0.63 s | 0.79 s |

`QUADRUPLET 3` saves no time, and it changes the answer. Against
`QUADRUPLET 2`, measured under WSL at commit `365afb3` on the fields Hsig,
Tm01 and Dir at the wet points (the builds give the same numbers on any
machine):

| Deck | Hsig, at the deck's own stop | Hsig, after 200 forced iterations |
|---|---|---|
| Voordelta | mean +2.0 mm, up to 11 cm; Tm01 up to 1.7 s | mean +3.2 mm, up to 22 cm; Tm01 up to 2.4 s |
| unstructured Voordelta | mean +3.0 mm, up to 3.2 cm | not run |
| so-rp physics on a small grid | up to 5 mm | up to 1 mm |
| the operational so-rp deck (135 output points) | mean +0.3 mm, up to 4.9 mm | not run |
| `examples/testmodels/slope` | up to 11 mm | up to 11 mm |
| strong current | up to 3 mm | up to 5 mm |
| nonstationary, regular grid | up to 0.5 mm | |

On Voordelta the two forms do not end in the same field: after 200
iterations they differ by more than 1 cm at 568 of the 9050 wet points and
by more than 5 cm at 263, up to 22 cm, while each of them moves by at most
1 to 4 cm between 100 and 200 iterations. With the under-relaxation of the so-rp deck (`ALFA=0.01`)
all three forms reach the same field within 1 mm.

## The array that was made at every visit

On 22 November 2026 a third pass of the OpenMP series of the full round
(`windows/full_round_2026_11_22_third_pass.ps1`,
`results/full-round-2026-11-22-third-pass.json`) gave times that did not
fit: the operational so-rp deck took 113 s on four threads and 84 s on six,
and single runs were 30 to 60% slower than others of the same build. The
script now records, for every run, how busy the logical CPUs were while it
ran: those of the run itself, the second hardware thread of the same cores,
and the rest. In the slow runs the other programs were not busier; the
run's own CPUs stood still part of the time (86% busy against 93%).

The cause was `URMSTOP(MCGRD)`, a local automatic array of `SWOMPU` (also
in upstream, since 40.88). gfortran takes every automatic array and every
array temporary from the heap, at every call, so every visit of a grid point
asked the heap for an array the size of the grid: 288 kB on so-rp, some 21
million times per run. Under Windows all threads of a program share one lock
for such requests; MPI processes do not, which is why the MPI times stayed
steady. `doc/measurements/malloc_sites.c`, loaded in front of the C library
under Linux, counts the requests per line of the program and found it.

`windows/stack_trial_2026_11_22.ps1` (`results/stack-trial-2026-11-22.json`)
shows that the heap is the cause. The source of `eac0131` built with
`-fstack-arrays`, which puts these arrays on the stack, ran the so-rp deck on
six threads in 49.0 s against 94.1 s for the normal build, and Voordelta
1.05 to 1.23 times as fast on one to six threads. With `URMSTOP` made once
per thread in `SWCOMP` and handed to `SWOMPU` (in commit `beeafae`), the
normal build is as fast as the stack build: 49.1 s against 49.1 s on so-rp,
and on Voordelta 1.03 to 1.09 times as fast as the stack build. Output is the
same. The stack build is a trial, not a build to use: a large array then
overflows the stack without a message. Eleven small automatic arrays per
visit (in SSURF, SBOT, BRKPAR, SWPSEL, SWAPAR, SWCAP, and more in ST6 and
the LTA) stayed for that round; `beeafae` later took most of them out as
well. So: no local array of grid size in a routine that runs at every grid
point. `windows/round_2026_11_22.ps1` repeats the round with the fix.

## The work of 22 November 2026: only what the run reads

The proposals of 22 November, worked out the same evening. The rule was:
compute only what something reads, for every run, and keep every change
that is measurably faster. Shares are of the
operational so-rp deck (perf, 4 threads, 10 iterations, under WSL2), times
of runs of each build in turn on the same CPUs; the timing round under
Windows follows below.

In the code, in the order of the commits:

- the source-term budget only at the grid points the output reads (6% of
  so-rp, which asks DISS at 135 points: 1313 of 72,524 grid points);
- three pieces of repeated work in the sweep (SWSTPC 28% less, the copy of
  the LTA factors, a double clearing in SWPSEL);
- LTO and `-fno-trapping-math -fno-math-errno` in the Release build (5%);
- large pages for the spectra under Linux (4.2%);
- quantities nobody reads: the near-bottom orbital motion in SINTGRL, the
  uniform wind in WINDP1, two tables in SWAPRE;
- the spectral velocities of an unstructured cell cleared only when
  written;
- the bottom friction added to a sector in one loop (SBOT 15% less);
- the limiter count in PHILIM and the clearing of unread budget columns
  (together 4.1%);
- settled grid points left out of a stationary iteration, `FREEZE` (so-rp
  2.3% less on one worker and 2.6% on two under Windows, neutral on four and
  six and on Voordelta; Hs within 0.2 mm rms; see the README);
- the sector copied to all frequencies at once in SWPSEL (17% less).

Tried and left out, because they were no faster (samples of the routine,
before / after):

- SINTGRL's sum over the directions with the loops interchanged (2470 /
  2659) or eight frequencies at a time: the sum is where the spectrum of
  the point first comes from memory, and the wait moves with it.
- RESCALE's test for negative values without an early exit (1747 / 1758),
  and the test folded into SOLMAT (RESCALE 1622 / 1379, but SOLMAT_KERNEL
  2220 / 3060).
- SOLMAT_KERNEL on a transposed copy of the sector (2240 / 2668).
- SWSNL2 filling UE with the frequencies outside (6829 / 7650).
- Prefetching the spectrum of the next grid point, twice (with a C helper,
  as gfortran has no prefetch): the cost moved into the prefetch; with
  large pages 9.83 / 9.82 s. `-fprefetch-loop-arrays`: 9.71 / 9.72 s.
- `DHS` and `DRTM01` filled after the stop (two stores per point per
  iteration in a loop that reads 1368 values), the separate budget terms
  in ADDDIS and DISS put off to after the stop: since the budget is
  computed at the output points only, ADDDIS is 0.1% of so-rp.
- SPROSD and SORDUP: SPROSD already has a vectorised fast branch; SORDUP
  waits for the spectra of the neighbours from memory (see prefetch).
- UE, SA1 and SA2 of SWSNL2 kept over the four sweeps: each sweep changes
  the spectrum they are made from. In a sector sweep no direction of UE is
  computed twice, so there is no halo to copy.

What is still an option, and why:

- `NUMERIC ANDERSON`: faster on ST6 (2.1 times) and on `quad_dia1` (40
  against 24 iterations), but slower on so-rp (42.4 against 35.7 s,
  measured on 22 November), where it saves only 2 to 3
  iterations and copies the spectra of the whole grid each time.
- `NUMERIC COARSE`: `COARSE 4` takes 25% off the so-rp run (23.33 against
  31.15 s on four performance cores, 17.48 against 23.01 s on six, under
  Windows on 22 November), but on Voordelta it gains nothing and the coarse
  computation comes on top, and on so-rp it moves a group of grid points
  behind a shoal by up to decimetres (with factor 2 by up to 1.1 m after
  160 iterations; the output points stay within 3 mm but one of 16 mm
  with factor 4; 21 November). A deck can ask for it after checking it
  against a forced run.
- `FREEZE 0`, `QUADRUPLET ... UPSTREAM`, `TRIAD ... UPSTREAM`: the upstream
  behaviour, for comparison.
- Large pages under Windows: Windows gives them only to a program whose
  user holds the right to lock pages in memory, which a normal user does
  not have; there is no form without it.

### Under Windows, before and after

`windows/round_2026_11_22_evening.ps1` (`results/evening-2026-11-22.json`),
on the performance cores, main at `ceb9d7a` (the afternoon of 22 November)
against the evening's work, medians:

| | `ceb9d7a` | after | factor |
|---|---:|---:|---:|
| so-rp deck, 1 worker | 126.8 s | 105.0 s | 1.21 |
| so-rp deck, 2 | 66.7 s | 55.6 s | 1.20 |
| so-rp deck, 4 | 37.4 s | 31.2 s | 1.20 |
| so-rp deck, 6 | 27.4 s | 23.0 s | 1.19 |
| Voordelta, OpenMP, 1 / 2 / 4 / 6 | 5.78 / 3.22 / 1.90 / 1.54 s | 5.32 / 2.88 / 1.74 / 1.39 s | 1.09 to 1.12 |
| Voordelta, serial | 5.57 s | 5.14 s | 1.08 |

The "after" build had FREEZE on, as it is by default. The answers differ
from ceb9d7a in the last digits through FREEZE; the runs of each build agree
with each other. `windows/freeze_2026_11_22.ps1`
(`results/freeze-2026-11-22.json`) times the same source with FREEZE on and
off: so-rp 105.04 against 107.49 s on one worker and 56.49 against 57.99 s on
two, with a spread of the runs of 0.2 to 3%; 31.27 against 31.46 s on four
and 23.43 against 23.97 s on six, within the spread; Voordelta within the
spread on 1 to 6 workers and serially. A first measurement under WSL2 had
given 22% on so-rp; there the run without FREEZE shared the memory bandwidth
with a reference run on other cores.

## The fork at `d596a10` against upstream, 23 November 2026

The fork at `d596a10` (main on 23 November 2026) runs Voordelta 5.3 times
as fast as upstream `43e9bbb` on one core with both built at `-O3`, and 7.6
times as fast as upstream as it builds itself. On six threads the factors
are 5.2 and 7.2, and with six MPI processes 5.0 and 6.9. On the operational
so-rp deck the fork is 8.2 times as fast as upstream at `-O3` on six
threads. The fork is its default Release build; upstream was built at `-O`
and at `-O3`, without any of the other options below. On 21 November, at
`eac0131`, the factor on one core at `-O3` was 3.2.

### How it was measured

As in "The whole round again on 21 November 2026": under Windows, GNU
Fortran 16.2.0 of MSYS2, one worker per performance core on the logical
CPUs 12, 14, 16, 18, 10 and 0, on mains power. The fork is the default
Release build of `d596a10` (`-O3` with link-time optimisation), serial,
with OpenMP and with MPI (MS-MPI 10.1).

**The upstream times are those of 21 November 2026.** Upstream has not
changed, and its runs take five times as long as the fork's, so on the
Voordelta series it was not timed again. Three anchor runs of upstream at
`-O3`, each right before a run of the fork, check that the laptop ran as
fast as on 21 November:

| Anchor, Voordelta | 21 November (median) | 23 November (one run) | |
|---|---:|---:|---:|
| serial build, 1 worker | 26.86 s | 27.65 s | 2.9% slower |
| OpenMP, 4 threads | 9.62 s | 10.22 s | 6.2% slower |
| MPI, 4 processes | 10.40 s | 10.83 s | 4.2% slower |

The serial and the MPI anchor lie within 5% of 21 November, so their
factors are computed from the medians of that day. The OpenMP anchor lies
6% above the median of 21 November. Five more runs of upstream on four
threads ("Checks" below) took 9.55, 10.75, 10.40 and 9.63 s, and one 49.3
s, in which its own CPUs were busy for only 1.6 of 4; that run is not
trusted. Upstream on four OpenMP threads was therefore 4 to 8% slower on
23 November than the median of 21 November. The OpenMP tables give the
factors from the median of 21 November; scaled with the anchor of 23
November (10.22 against 9.62 s) they are 5.55 to 5.96 instead of 5.22 to
5.61 at `-O3`. The true factor lies between the two. Upstream as it
builds itself ran once more serially (39.78 s, 2.6% above 21 November), on
four OpenMP threads (12.77 s, 1.7%) and on four MPI processes (14.86 s,
3.6%), so its factors hold within 4%.

The machine was quiet. Windows showed 0 to 22% load before and after the
series, and during the runs the other logical CPUs were busy for half a
CPU in the median (a browser and an editor). The runs of the fork lie
within 3% of each other in most cells; the exceptions are named below.

The so-rp deck had not been timed with upstream under Windows before. It
ran once on six threads in turn with the fork; a first run of upstream
without the per-CPU record had taken 196.6 s.

In every series all runs of the fork gave the same block files and the
same table. On Voordelta that is one Hsig file for the serial build, for
1, 2, 4 and 6 OpenMP threads and for 1, 2, 4 and 6 MPI processes.

[`windows/round_2026_11_23.ps1`](windows/round_2026_11_23.ps1) and
[`windows/sorp_2026_11_23.ps1`](windows/sorp_2026_11_23.ps1) are the
scripts,
[`windows/build_2026_11_23.cmd`](windows/build_2026_11_23.cmd) builds the
fork, and
[`windows/results/round-2026-11-23.json`](windows/results/round-2026-11-23.json)
has every run.

### Voordelta

One core, both programs built without OpenMP or MPI (five runs of the
fork):

| Upstream build | Upstream (21 Nov) | Fork | Fork vs upstream | On 21 November |
|---|---:|---:|---:|---:|
| default (`-O`) | 38.77 s | 5.09 s | 7.62x | 4.62x |
| `-O3` | 26.86 s | 5.09 s | 5.28x | 3.16x |

OpenMP threads (five runs of the fork):

| Workers | Upstream default | Fork | Factor | Upstream `-O3` | Fork | Factor |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 41.26 s | 5.16 s | 7.99x | 28.95 s | 5.16 s | 5.61x |
| 2 | 24.83 s | 3.20 s | 7.75x | 17.23 s | 3.20 s | 5.38x |
| 4 | 12.56 s | 1.76 s | 7.14x | 9.62 s | 1.76 s | 5.47x |
| 6 | 10.91 s | 1.51 s | 7.22x | 7.88 s | 1.51 s | 5.22x |

MPI processes (five runs of the fork):

| Workers | Upstream default | Fork | Factor | Upstream `-O3` | Fork | Factor |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 40.78 s | 5.26 s | 7.76x | 28.87 s | 5.26 s | 5.49x |
| 2 | 24.70 s | 3.24 s | 7.63x | 17.75 s | 3.24 s | 5.49x |
| 4 | 14.34 s | 2.09 s | 6.88x | 10.40 s | 2.09 s | 4.98x |
| 6 | 11.21 s | 1.64 s | 6.85x | 8.18 s | 1.64 s | 5.00x |

So with both sides at `-O3` the fork is now 5.3 times as fast as upstream
on one core, 5.2 to 5.6 times with OpenMP and 5.0 to 5.5 times with MPI;
on 21 November that was 3.2, 2.6 to 3.5 and 3.3 to 3.4 times. Against
upstream as it builds itself it is 6.9 to 8.0 times as fast. The gain
since 21 November is the work of 22 November in the two sections above.

Spread: the fork's OpenMP runs on one thread took 5.07 to 5.17 s and one
6.06 s; on six threads 1.41 to 1.65 s. One MPI run on six processes took
2.64 s, against 1.59 to 1.66 s for the other four; its own CPUs were busy
for 3.8 CPUs instead of 5.3, so one process waited. The medians stand
without those runs.

### The operational so-rp deck

The corrected template at the reference condition, each run to the deck's
own stop, OpenMP on six threads, one run each, in turn:

| | Upstream `43e9bbb` `-O3` | Fork `d596a10` | Factor |
|---|---:|---:|---:|
| 6 threads | 192.9 s | 23.4 s | 8.24x |

Both stopped after 38 iterations. Over the 130 output points that are wet
in both runs the mean Hsig is 1.651 m for the fork and 1.653 m for
upstream, as in doc/so-rp-and-41.31.md; the points differ by up to 25 mm (rms 3.9 mm).
The fork also finds five output points that upstream leaves dry (BF-56).
Over the whole field, 71,918 wet grid points, both have a mean of
1.347 m, and they differ by 5.2 mm rms and by up to 0.78 m at single
grid points 1 to 2 m deep. That difference is BF-63: with `TRIAD ...
UPSTREAM` the fork differs from upstream by at most 3.6 mm (rms 0.22 mm),
and with `NUMERIC ... FREEZE 0` as well by at most 1.0 mm (rms 0.02 mm),
and by at most 0.14 mm at the output points ("Checks" below). Part of the larger factor is probably the array of "The array that
was made at every visit": upstream still asks the heap for it at every
visit of a grid point, and under Windows all its threads wait for one lock
there. That share was not measured.

### Other routes

OpenMP builds of the fork, `eac0131` (21 November) / `d596a10`. No upstream
times exist for these decks; they were timed only against the fork before.
As on 21 November, the table gives the median on one thread, and on four
threads the fastest run for the six short decks and the median for `slope`
and the unstructured deck.

| Deck | 1 thread | 4 threads |
|---|---:|---:|
| so-rp physics on a small grid (`windows/decks/sorp_physics`) | 1.24 / 0.80 s = 36% less | 0.45 / 0.33 s |
| nonstationary, regular grid (`examples/nonstationary/regular`) | 0.57 / 0.49 s = 15% less | 0.31 / 0.38 s |
| nonstationary, S&L scheme with a current (`windows/decks/nonstat_sandl`) | 1.17 / 1.12 s = 4% less | 0.54 / 2.12 s |
| strong current (`windows/decks/current_strong`) | 0.24 / 0.23 s | 0.13 / 0.15 s |
| obstacles (`windows/decks/obstacle`) | 0.15 / 0.12 s = 20% less | 0.09 / 0.09 s |
| `examples/testmodels/sphys` | 3.00 / 2.00 s = 33% less | 1.02 / 0.87 s |
| `examples/testmodels/slope` | 7.90 / 5.08 s = 36% less | 2.89 / 1.83 s = 37% less |
| unstructured Voordelta (`examples/voordelta_unstructured`) | 62.14 / 45.93 s = 26% less | 33.66 / 25.23 s = 25% less |

On four threads the S&L deck took 2.12 to 3.23 s in all three runs, more
than on one thread; on 21 November its fastest run on four threads took
0.54 s. That is not a change in the program: on two to six threads this
deck spreads by a factor of two to four in every build since `eac0131`
("Checks" below). The other short decks on four threads take a few
tenths of a second and say little.

### The fastest build

The default Release build is not the only one possible. Six builds of
`d596a10` were timed on six OpenMP threads, each in turn with the default
build: Voordelta five runs each, the so-rp deck three. The table gives the
medians, default / candidate, and how far Hsig lies from the default build
(largest and rms difference over the wet points of Voordelta and of so-rp).
Every build took the same number of iterations (25 and 38) and gave no NaN.

| Build | Voordelta | so-rp deck | Hsig against the default build | |
|---|---:|---:|---|---|
| `-DSWAN_ARCH=x86-64-v3` (AVX2) | 1.54 / 1.56 s | 23.38 / 23.60 s | the same, byte for byte | not faster |
| `-DSWAN_NATIVE=ON` | 1.68 / 2.02 s | 23.52 / 23.82 s | the same, byte for byte | not faster |
| `-march=x86-64-v3 -ffp-contract=fast` (FMA) | 1.57 / 1.54 s | 23.10 / 23.21 s | 1.6 mm, rms 0.14 mm; 1.0 mm, rms 0.03 mm | not faster |
| `-march=native -ffp-contract=fast` | 1.64 / 1.60 s | 23.40 / 23.10 s | as the line above | within the spread |
| profile-guided (`SWAN_PGO`), default options | 1.45 / 1.47 s | 23.40 / 22.24 s = 5% less | the same, byte for byte | fastest |
| `-funsafe-math-optimizations` | 1.72 / 1.67 s | 23.44 / 23.44 s | 2.4 mm, rms 0.18 mm; 2.0 mm, rms 0.10 mm | not faster |

The runs of a build lay within 3% of each other on so-rp and within up to
a third on Voordelta, where a run takes a second and a half. Only the
profile-guided build is faster beyond that spread, and only on so-rp: its
three runs took 22.21 to 22.51 s, those of the default build 23.20 to
23.73 s. It was trained on the same two decks, on six threads, so the gain
on a deck it was not trained on may be smaller. It gives the same Hsig file
as the default build on 1, 2, 4 and 6 threads.

| Deck, 6 threads | Default build | Profile-guided | Gain | Upstream `-O3` | Factor |
|---|---:|---:|---:|---:|---:|
| Voordelta | 1.45 s | 1.47 s | none | 7.88 s (21 Nov) | 5.4x |
| so-rp deck | 23.40 s | 22.24 s | 5% | 192.9 s | 8.7x |

The default build is in the same series as the candidate, so its times
differ a little from those of the tables above. A profile-guided build
needs a build with counters, training runs and a second build: here two
builds of about three minutes and training runs of 35 s (Voordelta) and
627 s (so-rp), because the counters are updated atomically by all threads.
It is not part of the default build.
[`windows/build_candidates_2026_11_23.ps1`](windows/build_candidates_2026_11_23.ps1)
times the candidates,
[`windows/build_candidates_2026_11_23.cmd`](windows/build_candidates_2026_11_23.cmd),
[`windows/build_pgo_2026_11_23.ps1`](windows/build_pgo_2026_11_23.ps1) and
[`windows/build_unsafe_2026_11_23.cmd`](windows/build_unsafe_2026_11_23.cmd)
build them, [`windows/keep_run.ps1`](windows/keep_run.ps1) and
[`windows/compare_hs.py`](windows/compare_hs.py) compare their answers, and
[`windows/results/build-candidates-2026-11-23.json`](windows/results/build-candidates-2026-11-23.json)
has every run, with the default build under the name `upstream`.

### Checks

The round left questions, and each was measured again on 23 November 2026,
under Windows on the performance cores, on a quiet machine
([`windows/checks_2026_11_23.ps1`](windows/checks_2026_11_23.ps1),
[`windows/results/checks-2026-11-23.json`](windows/results/checks-2026-11-23.json)).
In a series of two programs the first is named `upstream` in the file even
when it is a build of the fork.

**The S&L deck spreads in every build.** On two to six threads the
nonstationary deck with a current (`windows/decks/nonstat_sandl`, 21 by 11
points, 60 time steps, the S&L scheme) takes one to four times as long from
run to run, and on two threads it is slower than on one. That holds for
every build since `eac0131`, so it is not a change of the program. Medians
of five runs, and in brackets the fastest and the slowest:

| Build | 1 thread | 2 threads | 4 threads | 6 threads |
|---|---:|---:|---:|---:|
| `eac0131` | 1.23 s | 1.58 s (1.13 to 2.36) | 0.75 s | 0.53 s |
| `eac0131` with `URMSTOP` once per thread | 1.24 s | 1.59 s | 2.21 s (0.78 to 2.66) | 1.15 s |
| `ceb9d7a` | 1.11 s | 1.71 s | 0.92 s (0.75 to 2.46) | 0.47 s |
| `d596a10` | 1.12 s | 2.39 s (1.24 to 3.25) | 0.85 s (0.73 to 2.43) | 0.99 s (0.45 to 1.98) |
| `d596a10`, `-fstack-arrays` (trial) | 1.10 s | 1.61 s | 0.58 s | 0.44 s |

On two threads the run's own CPUs were busy for only 1.2 to 1.8 of 2: the
threads stand still. Two things were looked at. S&L does not run in the
tiled wavefront of `beeafae` but in the older row pipeline, whose threads
wait at every point for the row before. And at every visit of a grid point `SWSIP`, the solver of the frequency direction with a
current, takes six arrays of one spectrum (3168 bytes) from the heap, and
`SINTGRL` one array of one frequency row: 48,000 requests per place in this
run, counted under Linux with `doc/measurements/malloc_sites.c`. Those
arrays were there in `eac0131` as well. Under Windows all threads wait for
one lock there; the trial build that puts automatic arrays on the stack
takes the median on four threads from 0.85 to 0.58 s, but the slow runs
stay. The other small decks show the same picture:
`nonstat_regular` (S&L, no current) takes 1.03 s on two threads against
0.48 s on one in `d596a10`, while the three stationary decks
(`current_strong`, `obstacle`, `sorp_physics`), which run in tiles, are
steady on one to six threads in `d596a10` and spread in `eac0131`.

**Slow runs of Voordelta on six threads are not other programs.** Of twenty
runs of the default build, six took 1.75 to 2.29 s against 1.43 to 1.58 s
for the others. In those runs the other CPUs were not busier (0.30 to 0.54
CPUs, once 1.07), and the run's own CPUs were less busy (4.1 to 4.9 of 6,
against 5.1 to 5.2). A probe that reads the processor time of the SWAN
process itself
([`windows/cpu_probe_2026_11_23.ps1`](windows/cpu_probe_2026_11_23.ps1),
[`windows/results/cpu-probe-2026-11-23.json`](windows/results/cpu-probe-2026-11-23.json))
found two slow runs in twenty (1.65 and 1.80 s against a median of 1.41
s). In both SWAN itself used more processor time (8.9 and 9.1 CPU seconds
against about 7.5), and other programs took 0.6 and 0.0 CPU seconds on
the run's CPUs: its threads were not pushed aside. What makes such a run
slow is not found.

**The wait policy makes no difference.** Threads that the OpenMP runtime
puts to sleep between parallel regions, and that Windows is slow to wake,
would give such runs. So the default build ran in blocks of five runs, in
turn without the variable and with `OMP_WAIT_POLICY=ACTIVE`, which keeps
the threads spinning
([`windows/wait_policy_2026_11_23.ps1`](windows/wait_policy_2026_11_23.ps1),
[`windows/results/wait-policy-2026-11-23.json`](windows/results/wait-policy-2026-11-23.json)).
Medians, with the fastest and the slowest run in brackets:

| Series | runs each | without | with `ACTIVE` |
|---|---:|---:|---:|
| Voordelta, six threads on performance cores | 10 | 1.40 s (1.36 to 1.47) | 1.41 s (1.37 to 1.48) |
| Voordelta, 22 threads on all logical CPUs | 10 | 1.85 s (1.54 to 2.19) | 1.85 s (1.61 to 2.17) |
| the S&L deck, two threads | 15 | 0.78 s (0.69 to 1.05) | 0.82 s (0.70 to 1.22) |
| the S&L deck, four threads | 15 | 0.58 s (0.49 to 2.12) | 0.54 s (0.49 to 3.15) |
| the S&L deck, four threads, a second pass | 15 | 0.78 s (0.49 to 2.70) | 0.66 s (0.48 to 1.15) |

The setting changes nothing that these runs can show, and on four threads
the S&L deck has slow runs with and without it (five and six of fifteen
above 1.3 times the median). How often a slow run comes differs through
the morning: Voordelta on six threads had six in twenty at a quarter to
nine and none in these twenty at half past ten, and the S&L deck took 0.7
to 1.05 s on two threads here against the 2.39 s of the table above. A
comparison of two series that are not timed in turn therefore says
nothing; the part `active` of the checks script, twenty runs with the
setting twenty minutes after twenty without, is in the results file and
is not used. During these blocks other programs kept one to three
CPUs busy. The series on all 22 logical CPUs is there to see whether
spinning threads hurt a user who sets no number of threads; it also shows
that Voordelta is slower on all CPUs than on the six performance cores.

**Other single slow runs.** The probe ran Voordelta twenty times on one
thread (5.06 to 5.38 s; SWAN's processor time follows the wall time, and
other programs took 0.03 to 0.21 CPU seconds of its CPU) and the deck with
a strong current twenty times (0.20 to 0.23 s). Neither repeated the run of
6.06 s on one thread or the run of 1.05 s of the round, so those two stay
unexplained. The MPI run of 2.64 s on six processes had other programs
busier (1.29 CPUs) and its own CPUs less busy (3.8 of 6); it is not
trusted.

**The native build is not slower.** Ten runs each, in turn, on six
threads: default 1.49 s (1.43 to 2.05), `SWAN_NATIVE` 1.58 s (1.47 to
1.95). The 2.02 s of the candidate table was slow runs as above.

**Profile-guided on decks it was not trained on.** Default / profile-guided,
in turn; medians of three runs (five for `sorp_physics`, two for the
unstructured deck):

| Deck | 1 thread | 6 threads |
|---|---:|---:|
| `examples/testmodels/sphys` | 2.05 / 1.91 s = 7% less | 1.00 / 0.81 s |
| `examples/testmodels/slope` | 4.96 / 4.73 s = 5% less | 1.52 / 1.80 s |
| so-rp physics on a small grid | 0.80 / 0.77 s = 4% less | 0.33 / 0.33 s |
| unstructured Voordelta | 45.1 / 48.0 s = 6% more | 18.6 / 19.4 s = 4% more |

On six threads the runs of `sphys` and `slope` spread by up to a third, so
those cells say nothing. The profile-guided build together with
`-funsafe-math-optimizations` took 21.61 s on the so-rp deck on six threads
against 23.41 s for the default build (8% less), with FMA (`-march=x86-64-v3
-ffp-contract=fast`) 21.84 against 23.24 s (6% less); on Voordelta both
were within the spread. They change Hsig by at most 2.2 and 1.7 mm on
Voordelta (rms 0.18 and 0.15 mm) and 2.0 and 1.0 mm on so-rp, with the same
number of iterations. Whether they beat the profile-guided build alone (5%
on so-rp) was not timed in one series.

**MPI scales less well than OpenMP now.** MPI, `eac0131` / `d596a10`, three
runs each in turn: 8.81 / 5.30 s on one process, 3.27 / 2.12 s on four,
2.46 / 1.64 s on six. From one to four workers MPI now gains 2.50 times and
OpenMP 2.93 times; on 21 November it was 2.69 and 2.59 times. What a run on
four workers takes beyond a quarter of the time on one is 1.07 s and 0.80 s
for MPI, and 1.13 s and 0.47 s for OpenMP: the tiled wavefront of `beeafae`
took the waiting out of the OpenMP sweep, and MPI does not use it.

**so-rp against upstream.** Runs of the fork with the switches back to
upstream behaviour, compared with the upstream run on Hsig over the whole
field and on the output table: as it is, up to 0.78 m (rms 5.2 mm); with
`TRIAD ... UPSTREAM`, up to 3.6 mm (rms 0.22 mm); with `NUMERIC ... FREEZE
0` as well, up to 1.0 mm (rms 0.02 mm), and up to 0.14 mm at the output
points. The largest difference lies at a grid point 2.0 m deep (x 27,740, y
401,600), where the fork gives 2.00 m and upstream 1.22 m. All grid
points that differ by more than 5 cm lie 1 to 2 m deep. `QUADRUPLET ...
UPSTREAM` does not apply: the deck uses `QUAD IQUAD=2`.

**The heap requests, taken out.** Commit `c6a914f` gives `SWSIP` work
arrays that belong to the thread, made once for the run, and writes the
product of two pointers in `SINTGRL`, which gfortran made with a temporary
array at every visit of a grid point in every run, as a loop. The S&L deck
then asks the heap 6,500 times instead of 534,000, and a nonstationary
Voordelta run with a current 4,000 times instead of 992,000. `d596a10` /
`d596a10` with that change, in turn (medians; three runs for the first
deck, five for the others):

| Deck | 1 thread | 2 threads | 4 threads | 6 threads |
|---|---:|---:|---:|---:|
| Voordelta nonstationary, with a current | 26.00 / 24.86 s | 15.07 / 14.30 s | 8.28 / 7.72 s | 6.44 / 5.93 s |
| Voordelta, stationary | 5.32 / 5.27 s | 2.93 / 2.93 s | 1.67 / 1.64 s | 1.33 / 1.32 s |
| so-rp physics on a small grid | 0.78 / 0.77 s | 0.49 / 0.53 s | 0.30 / 0.31 s | 0.29 / 0.29 s |
| the S&L deck | 1.15 / 1.10 s | 0.88 / 0.87 s | 0.58 / 0.50 s | 0.86 / 0.63 s |

On the deck with a current that is 4 to 8% less, more with more threads,
with runs within 2% of each other; on the stationary Voordelta run 1 to 2%,
within the spread. The S&L deck still spreads. Both builds gave the same
output in every series. The decks are
[`windows/decks/voordelta_nonstat`](windows/decks/voordelta_nonstat) and
[`windows/decks/voordelta_nonstat_current`](windows/decks/voordelta_nonstat_current):
`examples/voordelta` run nonstationary with the S&L scheme, 30 time steps
of one minute, without and with a uniform current.

**The S&L scheme in the tiled wavefront does not pay.** The S&L scheme
reads the new time level only upwind along the axes (three points back in
the row and in the column, `SANDL`), and its diagonal and downstream points
only from the old level, so it can run in the tiles of the wavefront
unchanged ([`windows/tiled_sl.patch`](windows/tiled_sl.patch), on
`d596a10`). It gives the same output as the row pipeline, byte for byte, at
1, 2, 4 and 6 threads. But it is not faster. With the heap change in both
builds, row pipeline / tiles: Voordelta nonstationary 6.06 / 5.80 s on two
threads, 3.61 / 3.57 s on four and 2.74 / 2.89 s on six; with a current
14.29 / 13.86 s, 7.87 / 8.42 s and 5.93 / 6.62 s. On a grid of this size the
row pipeline has rows enough for every thread, and the tiles lose on four
and six threads. The S&L deck of 21 by 11 points, where the tiles might
help, could not be timed cleanly (below). The change is not taken.

**SIMD in the DIA matrix update and in the LTA loop.** gfortran left two
loops of the source terms scalar: the update of the matrix in `SWSNL2`,
where the two possible values were computed inside the `MERGE` that chooses
between them, and the loop over the frequencies in `SWLTA`, whose tests for
a lower harmonic outside the spectrum depend on the frequency. The first
now computes both values before it chooses; the second takes the lowest
frequencies, where a harmonic can fall outside, apart from the rest, where
none does. The compiler report (`-fopt-info-vec-optimized`) names both
loops as vectorised with 16-byte vectors, and neither before. `d596a10` /
`d596a10` with that change, in turn
([`windows/results/simd-2026-11-23.json`](windows/results/simd-2026-11-23.json);
medians of three runs on the so-rp deck and of five on the others):

| Deck | 1 thread | 6 threads |
|---|---:|---:|
| operational so-rp deck | 107.3 / 106.0 s | 23.09 / 22.76 s |
| Voordelta | 5.24 / 5.21 s | 1.36 / 1.35 s |
| so-rp physics on a small grid | 0.84 / 0.85 s | |
| `examples/testmodels/sphys` | 2.10 / 2.03 s | |

That is 1% on the so-rp deck and 3% on `sphys`, the decks that compute the
LTA, and nothing on Voordelta, which has no triads. On the so-rp deck on
one thread each of the three runs with the change was faster than the run
beside it, but the runs of one build lie 4% apart, so the gain there is at
the edge of what these series can show. The output is the same byte for
byte in every series, on 1, 2, 4 and 6 threads on Voordelta and on 1 and 6
on the so-rp deck, and under Linux on eight example decks. Other programs
kept one to two CPUs busy during these runs. The change is taken (commit
`c6a914f`): it costs nothing anywhere.

**Disturbed runs.** Between 09:29 and 09:36 on 23 November another program
built SWAN under Windows and ran it under WSL on this machine; the series
timed in that window (the first timing of the tiles with a current, on the
S&L deck, on `nonstat_regular` and on the so-rp physics) do not count, and
the tiles were timed again with the heap change. In the last two series of
that second timing (the S&L deck and `nonstat_regular`, 09:56 to 09:57)
the other CPUs were busy for 2 to 7 CPUs, so those are not used either.
All runs are in the results file.

## A nonstationary deck: La Parguera, Puerto Rico, 23 November 2026

Every deck above is stationary, or nonstationary without a changing depth.
The validation run of Rivera Ramos et al. (La Parguera, Puerto Rico; Zenodo
record 24170355) is nonstationary on a curvilinear grid of 284 x 450 points
of 6 m, with wind, an hourly water level, a friction field, TPAR boundaries
and quadruplets off. Shortened to 12 hours of model time (24 steps of
30 minutes; the header of `windows/prico_2026_11_23.ps1` says how the deck was made),
upstream `43e9bbb` at `-O3` and the fork at `14c4d25` (`windows/build_pr1123.cmd`),
both OpenMP built by MSYS2 gfortran 16.2, ran in turn under Windows on six
workers, one per performance core (logical CPUs 12, 14, 16, 18, 10, 0),
three times each, on mains, with other programs using about one of the 22
logical CPUs:

| program | run 1 | run 2 | run 3 | median |
|---|---|---|---|---|
| upstream | 75.76 s | 76.62 s | 75.91 s | 75.91 s |
| fork | 32.99 s | 33.37 s | 33.10 s | 33.10 s |

The fork is 2.3 times as fast. Each program gave the same output in all
three runs. Fork and upstream run serially under Linux on the same 12 hours
differ in 23 of the 639,000 values of the Hs field (every 3 hours) by at
most 1 mm, and not at all in the table at the sensors.

Run with `-Check`, the same script then ran each program once on 1, 2, 4
and 6 workers (same CPUs, same machine state, on 23 November 2026 after the
review of the merge): each program gave byte for byte the same Hs field and
sensor table at every number of workers, the same as in the speed runs
above, so the output does not depend on the number of threads. The times of
that series, one run each:

| workers | upstream | fork | factor |
|---|---|---|---|
| 1 | 290.6 s | 153.6 s | 1.9 |
| 2 | 198.4 s | 83.2 s | 2.4 |
| 4 | 111.9 s | 46.3 s | 2.4 |
| 6 | 74.6 s | 32.7 s | 2.3 |

Upstream runs 3.9 times as fast on six workers as on one, the fork 4.7
times.

The check was then made stricter (-Check as it is now: each program twice
on 1, 2, 4 and 6 workers, then three runs with six threads on three cores,
every run required to end normally with both output files). For the fork
all eleven runs passed with one checksum of the Hs field, the same as
above. Upstream's eight runs on 1, 2, 4 and 6 workers passed as well, with
one checksum; the run was stopped on request before upstream's three runs
with six threads on three cores. The two repetitions, in seconds:

| workers | upstream | fork |
|---|---|---|
| 1 | 291.0, 288.5 | 149.4, 152.0 |
| 2 | 218.3, 192.9 | 83.2, 84.2 |
| 4 | 116.3, 123.5 | 45.0, 44.9 |
| 6 | 76.0, 77.7 | 32.7, 32.7 |

The fork repeats within 2%, upstream within 12% (its second run on two
workers had other programs busy on almost three logical CPUs).

The water level changes every hour, so SWAN solves at every grid point a
penta-diagonal system with Stone's SIP solver (`SWSIP`), which a stationary
deck or a constant depth without current does not need. A `perf` profile
under WSL of 2 model hours on one core puts 50% of upstream's time in it
and 33% of the fork's, about 56 s against 12 s of a total of 112 s and
38 s. It stays the largest single part of the fork's time on any
nonstationary run with a tide or a current.

An earlier single run under WSL on one core, with the deck of the whole
first 6 hours and other programs busy, gave the fork 201 s against 173 s
for upstream. It does not hold: under WSL on the same machine an hour later
the fork took 38 s and upstream 112 s for 2 hours, and a build of the
fork before `c6a914f` took the same 38.7 s, so it was not that change
either.

### After the nonstationary speedups (`22fedc8`, 23 November 2026)

Commit `22fedc8` addresses those nonstationary bottlenecks: it keeps the
dispersion cache active when `DYNDEP` is set (`SWAPRE` fills it in
parallel and reuses it across time steps), copies `system_matrix_t` into
contiguous arrays in `SWSIP` and solves the case of one range of
directions for every frequency (`SWSIP_SAME_RANGE`) with a direct Thomas
solve or SIMD line-Jacobi sweeps, falling back to the ILU(0) iteration of
SIP, all with the acceptance tests of SIP. It computes Cartesian advection
directly in `STRSXY` and `SANDL` without filling `CAX`/`CAY` for the whole
stencil, vectorises `STRSSI`, `STRSD` and `SWPSEL`, caches `WINDP1` by
`(WX, WY)`, skips `INSAC`/`SWSTPC` on single-iteration nonstationary steps
that need neither (no `DHS`/`DTM` output, no test point, no `BKD`
breaking), and reuses per-thread sweep scratch across time steps.

Measured on 23 November 2026 under Windows on the same six performance
cores (logical CPUs `12, 14, 16, 18, 10, 0`), OpenMP Release builds with
MSYS2 gfortran 16.2 (`windows/build_nonstat_opt123.cmd` and
`windows/bench_nonstat_opt123.ps1`), in turn against upstream `43e9bbb`
(`-O3` OpenMP) and against the earlier fork build `pr1123` (`14c4d25`).

Puerto Rico 12 hours (`decks-pr/prico12h`, BSBT with hourly water level;
medians of two runs at 1, 2, 4 and 6 workers, and three runs in a separate
6-worker series):

| workers | CPUs | upstream `43e9bbb` | fork `14c4d25` | fork `22fedc8` | `22fedc8` vs upstream | `22fedc8` vs `14c4d25` |
|---:|---|---:|---:|---:|---:|---:|
| 1 | `12` | 303.02 s | 150.72 s | 65.80 s | 4.61x | 2.29x |
| 2 | `12 14` | 186.99 s | 83.69 s | 37.53 s | 4.98x | 2.23x |
| 4 | `12 14 16 18` | 107.61 s | 44.95 s | 20.05 s | 5.37x | 2.24x |
| 6 | `12 14 16 18 10 0` | 78.93 s | 32.70 s | 14.94 s | 5.28x | 2.19x |
| 6 (3 reps) | `12 14 16 18 10 0` | 89.57 s | 33.10 s | 16.80 s | 5.33x | 1.97x |

All runs of `22fedc8` on 1, 2, 4 and 6 workers ended normally with one
`Hs` field and one sensor table. The sensor table is byte for byte that of
upstream, and so that of `14c4d25`.

Voordelta nonstationary with a current (`voordelta_nonstat_current`, S&L,
10 steps; medians of three runs in turn against upstream `43e9bbb` and, at
1 and 6 workers, against `14c4d25`):

| workers | upstream `43e9bbb` | fork `14c4d25` | fork `22fedc8` | `22fedc8` vs upstream | `22fedc8` vs `14c4d25` |
|---:|---:|---:|---:|---:|---:|
| 1 | 64.56 s | 24.61 s | 14.44 s (14.52 s) | 4.47x | 1.69x |
| 2 | 35.92 s | | 8.46 s | 4.25x | |
| 4 | 20.73 s | | 5.42 s | 3.82x | |
| 6 | 14.63 s | 5.72 s | 3.62 s (3.50 s) | 4.04x | 1.63x |

Voordelta nonstationary without a current (`voordelta_nonstat`, S&L, 10
steps; medians of three runs in turn against upstream `43e9bbb` and, at 1
and 6 workers, against `14c4d25`):

| workers | upstream `43e9bbb` | fork `14c4d25` | fork `22fedc8` | `22fedc8` vs upstream | `22fedc8` vs `14c4d25` |
|---:|---:|---:|---:|---:|---:|
| 1 | 52.07 s | 9.88 s | 7.46 s (7.44 s) | 6.98x | 1.33x |
| 2 | 29.34 s | | 4.44 s | 6.61x | |
| 4 | 16.80 s | | 2.81 s | 5.97x | |
| 6 | 11.63 s | 2.75 s | 1.96 s (1.94 s) | 5.93x | 1.42x |

Both Voordelta nonstationary decks give byte for byte the same `Hs` block
and site table as `14c4d25` at every worker count (`CE186C0483B3CF41` and
`4F3BA7EDBB11ABB9`). Under Linux on one pinned core (`taskset -c 0`,
`SWAN_LTO=OFF`), stationary `examples/voordelta` also stays bit-identical
to `e9a5a59` and drops from 5.45 s to 5.18 s.

#### Time in the spectral solve (24 November 2026)

How much of the gain on Puerto Rico comes from `SWSIP` was measured with
SWAN's own timers, under Windows on one thread (logical CPU 12, a
performance core): upstream `43e9bbb` (`-O3` OpenMP, `switch.pl -timg`) and
the fork at `14c4d25` and at `22fedc8` (OpenMP Release, `-DTIMG=ON`), the
12-hour deck with `TEST 1,0` so that the PRINT file holds the timing table,
two rounds in alternating order (`windows/build_timg_1124.cmd` and
`windows/bench_timg_1124.ps1`). The row "solving system" (timers 119 and
120) holds `SOLPRE` and the solvers
(`SWSIP`, `SOLMT1` and the tridiagonal solver), timed at the same place in
all three programs. Every step makes one iteration (`ITERMX 1`), so the
three programs solve the same number of systems, and they write the same
sensor table byte for byte. Wall-clock time, mean of the two runs of each
fork build; for upstream the second run, because during its first a build
and test runs under WSL shared the machine (114.8 s and 303.2 s):

| | upstream `43e9bbb` | fork `14c4d25` | fork `22fedc8` |
|---|---:|---:|---:|
| solving system | 109.0 s | 59.5 s (59.7, 59.3) | 19.3 s (19.5, 19.1) |
| whole run, with timers | 289.4 s | 267.3 s | 180.1 s |
| whole run, without timers (one worker, table above) | 303.02 s | 150.72 s | 65.80 s |

The spectral solve takes 40 s less than at `14c4d25`, 3.1 times less time,
and 5.6 times less than upstream. Upstream's timers cost nothing
measurable, but the fork's do: it times many small parts at every grid
point and also reads the processor time, so its timed runs take 1.8
(`14c4d25`) and 2.7 (`22fedc8`) times as long as without timers. Part of
that cost falls inside the timed solve, and it is the same in both fork
builds, which solve as often. It drops out of the difference of 40 s, which
is about half of the 85 s that the whole run gains without timers; the
factors 3.1 and 5.6 are, if anything, too low.

## Puerto Rico and Columbia River, 24 November 2026

Two validation cases timed against upstream on a quiet machine, under
Windows on six workers, one per performance core (logical CPUs 12, 14, 16,
18, 10, 0), the two programs in turn. Upstream is `43e9bbb` at `-O3`, the
fork the source of `70e397a` (`windows/build_m1124.cmd`: OpenMP, Release,
default options), both built by MSYS2 gfortran 16.2. Other programs used
1.7 to 2.0 of the 22 logical CPUs during the runs, on CPUs of their own.

**Puerto Rico** (the 12-hour deck of the section above,
`windows/prico_2026_11_24.ps1`), three runs each:

| program | run 1 | run 2 | run 3 | median |
|---|---|---|---|---|
| upstream | 75.37 s | 77.37 s | 75.24 s | 75.37 s |
| fork | 16.26 s | 15.94 s | 17.07 s | 16.26 s |

The fork is 4.6 times as fast, against 2.3 times at `14c4d25` on
23 November. Each program gave the same output in all three runs.

**Columbia River** (`validation/cases/columbia_river.json`): the 21
stationary hours, each a chain of four nested decks (`pnw`, `pnw_250`,
`cr_80`, `gh_80`), run as the validation runner runs them
(`windows/columbia_2026_11_24.ps1`, decks written by
`doc/measurements/columbia_decks.py`). Two rounds, the sum over the 21
hours per grid:

| grid | upstream, rounds 1 and 2 | fork, rounds 1 and 2 | factor |
|---|---:|---:|---:|
| `pnw` | 206.4, 225.4 s | 43.6, 43.7 s | 4.95 |
| `pnw_250` | 689.4, 751.1 s | 137.6, 149.9 s | 5.01 |
| `cr_80` | 782.1, 833.3 s | 159.1, 173.4 s | 4.86 |
| `gh_80` | 316.7, 334.5 s | 72.6, 76.4 s | 4.37 |
| whole chain | 1994.6, 2144.2 s | 412.9, 443.4 s | 4.83 |

The factor is the sum of both rounds of upstream over that of the fork.
Every deck ended normally, and each program gave the same spectra at the
buoys in both rounds. Hm0 at the four buoys differs between fork and
upstream by at most 5.9 mm.

## The nonstationary work of 25 November 2026

Main at `471f379`, with the work on nonstationary S&L runs of `22bc76d`,
against main at `70e397a`, the two in turn under Windows on the performance
cores (logical CPUs 12, 14, 16, 18, 10, 0), both OpenMP Release builds by
MSYS2 gfortran 16.2 (`windows/build_m1125.cmd`, `windows/build_m1124.cmd`),
median of three runs, one for so-rp (`windows/round_2026_11_25.ps1`; the
runs are in `windows/results/round-2026-11-25.csv`). Upstream was not run
again; its factors below use the upstream times of 21, 23 and 24 November
above. `70e397a` ran Puerto Rico on six workers in 15.09 s, against 16.26 s
on the evening of 24 November, so the machine was about 7% faster than
then, and a factor against those upstream times is that much too high.

| Deck | Workers | `70e397a` | `471f379` | Change |
|---|---:|---:|---:|---:|
| Voordelta nonstationary, S&L, water level, obstacles (`windows/decks/voordelta_nonstat_wlev`) | 1 | 10.27 s | 8.81 s | 14.2% less |
| | 2 | 6.04 s | 5.40 s | 10.7% less |
| | 4 | 3.24 s | 2.78 s | 14.2% less |
| | 6 | 2.37 s | 2.08 s | 12.2% less |
| Voordelta nonstationary with a current (`windows/decks/voordelta_nonstat_current`) | 1 | 13.38 s | 11.90 s | 11.1% less |
| | 2 | 7.86 s | 7.17 s | 8.8% less |
| | 4 | 4.26 s | 3.82 s | 10.2% less |
| | 6 | 3.25 s | 2.82 s | 13.2% less |
| Puerto Rico, 12 hours | 1 | 71.79 s | 68.02 s | 5.3% less |
| | 2 | 38.34 s | 36.03 s | 6.0% less |
| | 4 | 20.14 s | 19.41 s | 3.6% less |
| | 6 | 15.09 s | 14.25 s | 5.6% less |
| Voordelta stationary | 1 | 5.21 s | 5.13 s | the same |
| | 6 | 1.34 s | 1.33 s | the same |
| operational so-rp deck | 6 | 22.20 s | 22.50 s | the same (one run) |

Puerto Rico runs with BSBT, which the S&L work does not touch; its gain
comes from the solver in spectral space and the row pipeline. Each program
gave the same output in all its runs, and the two programs the same output
on every deck except Puerto Rico, where 17 of the 639,000 Hs values differ
by 0.1 mm (the early exit of `SWSIP_SAME_RANGE`).

Against upstream `43e9bbb` at `-O3`, from the times of upstream above:

| Deck | Workers | Upstream | `471f379` | Factor |
|---|---:|---:|---:|---:|
| Puerto Rico | 1 | 290.6 s (23 Nov) | 68.02 s | 4.3x |
| | 2 | 198.4 s (23 Nov) | 36.03 s | 5.5x |
| | 4 | 111.9 s (23 Nov) | 19.41 s | 5.8x |
| | 6 | 75.37 s (24 Nov) | 14.25 s | 5.3x |
| Voordelta stationary | 1 | 28.95 s (21 Nov) | 5.13 s | 5.6x |
| | 6 | 7.88 s (21 Nov) | 1.33 s | 5.9x |
| operational so-rp deck | 6 | 192.9 s (23 Nov) | 22.50 s | 8.6x |

With the machine 7% faster than on 24 November, Puerto Rico on six
workers is about 4.9 times as fast as upstream, against 4.6 times then.

## A cheaper iteration for BSBT and S&L, 25 and 27 November 2026

The work on the cost of one iteration (BSBT in single precision, direction
weights once per point visit, the direction sum of `SINTGRL`, bottom
friction before the frequency loop, the packing of `SWSIP_SAME_RANGE`, and
`-fno-tree-loop-distribute-patterns`) against main at `2e31f61`, the two in
turn under Windows, OpenMP Release builds by MSYS2 gfortran 16.2. The so-rp
decks are one hour of the storm of 20 November 2024, six steps of ten
minutes with five iterations each, started from a hotfile; like the so-rp
grid they are not in git.

On 25 November (`windows/round_bsbt_2026_11_25.ps1`, built by
`windows/build_bsbt1125.cmd`; median of three runs; the runs are in
`windows/results/round-bsbt-2026-11-25.csv`):

| Deck | Workers | `2e31f61` | bundle | Change |
|---|---:|---:|---:|---:|
| so-rp storm hour, BSBT | 1 | 103.4 s | 103.0 s | the same |
| | 2 | 56.2 s | 53.2 s | 5.2% less |
| | 4 | 30.3 s | 28.7 s | 5.5% less |
| | 6 | 21.7 s | 21.2 s | 2.1% less |
| so-rp storm hour, S&L | 1 | 113.5 s | 115.7 s | not settled |
| | 6 | 32.5 s | 27.7 s | 14.6% less |
| Voordelta nonstationary, S&L, water level, obstacles | 1 | 9.28 s | 9.57 s | not settled |
| | 6 | 2.30 s | 2.17 s | 5.7% less |
| Voordelta stationary | 1 | 5.28 s | 5.37 s | not settled |
| | 6 | 1.38 s | 1.34 s | 2.4% less |

During the BSBT series the rest of the machine used 0.7 to 1.7 logical
CPUs; during the other three, 1 to 5, so their one-worker times spread more
than the differences.

The source of 25 November summed the directions in `SINTGRL` with an
`!$OMP SIMD` reduction. A build without OpenMP ignores that directive, so a
serial or MPI build summed in another order than an OpenMP build and the
builds disagreed in the last digits. The sum is now written out in eight
partial sums, which every build adds in the same order. On 27 November the
committed source was timed again on one worker, on performance core 12
(`windows/round_bsbt_1w_2026_11_27.ps1`, built by
`windows/build_bsbt1127.cmd`; the runs are in
`windows/results/round-bsbt-2026-11-27.csv`). The machine was slower than on
25 November, and the rest of it used 1.2 to 4.3 logical CPUs, so the two
short Voordelta series were run again with ten runs each:

| Deck | Runs | `2e31f61` | bundle | Change |
|---|---:|---:|---:|---:|
| so-rp storm hour, BSBT | 3 | 114.5 s (fastest 105.5 s) | 99.9 s (fastest 99.8 s) | 5 to 13% less |
| so-rp storm hour, S&L | 3 | 145.9 s | 135.1 s | 7.4% less |
| Voordelta nonstationary, S&L, water level, obstacles | 10 | 10.79 s | 10.36 s | 4.0% less |
| Voordelta stationary | 10 | 6.23 s | 6.09 s | 2.2% less |

On S&L every run of the bundle was faster than every run of main. On one
worker the bundle is therefore not slower, and on the so-rp decks it is
faster. The times on several workers were not repeated with the committed
source. Each program gave the same output in all its runs and at every
number of workers.

On 28 November the committed source (`5e6a049`, the same build as on 27
November) was timed against `2e31f61` on 1, 2, 4 and 6 workers
(`windows/round_bsbt_multi_2026_11_28.ps1`; the runs are in
`windows/results/round-bsbt-2026-11-28.csv`). The machine was not quiet:
other programs used 1 to 12 logical CPUs, and the slow runs are the ones
during which they used the most. The table gives the median, and the
fastest run, during which the rest of the machine used the least:

| Deck | Workers | `2e31f61` median (fastest) | `5e6a049` median (fastest) | Change, median / fastest |
|---|---:|---:|---:|---:|
| so-rp storm hour, BSBT | 1 | 114.9 s (108.3 s) | 101.2 s (97.8 s) | 11.9% / 9.7% less |
| | 2 | 59.9 s (55.2 s) | 52.2 s (52.0 s) | 12.9% / 5.7% less |
| | 4 | 29.8 s (29.6 s) | 28.8 s (28.5 s) | 3.3% / 3.5% less |
| | 6 | 24.9 s (21.8 s) | 23.9 s (22.6 s) | 3.9% less / 3.9% more |
| so-rp storm hour, S&L | 1 | 119.3 s (116.9 s) | 110.8 s (108.8 s) | 7.1% / 6.9% less |
| | 2 | 67.3 s (65.8 s) | 65.0 s (62.9 s) | 3.4% / 4.3% less |
| | 4 | 37.4 s (37.0 s) | 35.7 s (35.0 s) | 4.7% / 5.3% less |
| | 6 | 31.1 s (27.2 s) | 31.9 s (27.1 s) | 2.7% more / the same |
| Voordelta nonstationary, S&L, water level, obstacles (10 runs) | 1 | 8.91 s (8.56 s) | 8.60 s (8.22 s) | 3.5% / 4.0% less |
| | 2 | 5.18 s (4.93 s) | 5.08 s (4.75 s) | 2.0% / 3.7% less |
| | 4 | 2.91 s (2.73 s) | 2.80 s (2.65 s) | 3.9% / 2.9% less |
| | 6 | 2.16 s (2.05 s) | 2.26 s (2.02 s) | 4.4% more / 1.5% less |
| Voordelta stationary (10 runs) | 1 | 5.13 s (4.97 s) | 4.96 s (4.84 s) | 3.2% / 2.6% less |
| | 2 | 2.85 s (2.81 s) | 2.81 s (2.75 s) | 1.4% / 2.1% less |
| | 4 | 1.63 s (1.60 s) | 1.64 s (1.60 s) | the same |
| | 6 | 1.34 s (1.30 s) | 1.30 s (1.25 s) | 3.2% / 3.8% less |

On one to four workers the committed source is faster on every deck, by 3
to 12% on so-rp and 2 to 4% on Voordelta. On six workers the difference is
smaller than the spread between runs, which on that day was large: neither
build was faster. The 14.6% on six workers with S&L of 25 November was not
found again; there the median of `2e31f61` was 32.5 s, now 31.1 s. Each
program again gave the same output in all its runs and at every number of
workers.

## The speed suite, night of 1 to 2 December 2026

The first round of the speed suite
([speed-test-plan.md](speed-test-plan.md), decks by
[speed_decks.py](speed_decks.py) at `335a764`, with the option decks of
series E as they are now). It answers three questions: what the branch of
30 November and 1 December (`c04cb8d` to `6cfde02`) gained on each route,
what each commit of it gained on its own routes, and where the fork now
stands against upstream and against itself before the speed work.

### How it was measured

- Native Windows, Intel Core Ultra 9 185H, performance cores only (logical
  CPUs 12, 14, 16, 18, 10 and 0, one per core), on mains power, between
  23:05 and 04:57. Script
  [windows/round_suite_2026_12_01.ps1](windows/round_suite_2026_12_01.ps1)
  through [windows/speed_suite.ps1](windows/speed_suite.ps1).
- The fork: OpenMP, Release, default options (with LTO), MSYS2 gfortran
  16.2, built by [windows/build_suite.cmd](windows/build_suite.cmd) from
  `git archive` of each commit. Upstream `43e9bbb` at `-O3` with
  `-fno-ivopts -fno-ipa-cp-clone` (the build of November, see "Repeating
  the measurement"); `e68e9be` the OpenMP Release build of November.
- The two programs of a series ran in turn on the same CPUs, which one
  went first alternating; every table gives the median of three runs.
  Upstream and `e68e9be` take 3 to 19 times as long as the fork, so
  against upstream all decks ran on 6 workers and ten decks also on 1;
  against `e68e9be` on 1 and 6.
- The machine was not otherwise in use, but not empty: in the median run
  1.7 to 2.0 other logical CPUs were busy (other programs, among them
  editors and idle agents), the other halves of the measured cores
  0.0 to 0.1. Within one program and number of workers the three runs lay
  within 13% of each other for the median deck, within 47% at worst
  (upstream on `n_mud`, 6 workers).
- Several decks take less than the 5 s on one core that the plan asks
  for (Windows runs them faster than WSL, where they were sized); the
  shortest take about a second on 6 workers. They will be made longer in
  the next version of the suite; the factors here hold, because the two
  programs ran in turn, but a difference of a few percent on such a deck
  says little.
- Every run recorded a checksum of its output. Every program gave the same
  output in all its runs, at every number of workers, on every deck,
  except upstream on the three unstructured decks, whose output changes
  from run to run (the known upstream fault BF-17). The size of the
  difference between `e399889` and `6cfde02` was judged with
  `scripts/quick_check.py` on 1 December 2026: Hs differs by at most
  2.5 mm (rms at most 0.4 mm) on its eight decks, with the same number of
  iterations; that is well within the convergence error of those decks
  (at `2e31f61`, doubling the iterations moved Hs by 5 to 36 mm).

A cell gives the factor (time of the other program divided by that of the
fork under test; above 1 the fork is faster) and, in brackets, the time of
the fork under test.

### The branch of 30 November and 1 December: `6cfde02` against `e399889`

| Deck | Route | 1 w | 2 w | 4 w | 6 w |
|---|---:|---:|---:|---:|---:|
| `s_komen` | 15 | 1.37 (3.80 s) | 1.27 (2.17 s) | 1.31 (1.24 s) | 1.32 (0.97 s) |
| `s_westhuysen` | 20 | 1.32 (5.12 s) | 1.32 (2.92 s) | 1.33 (1.62 s) | 1.26 (1.37 s) |
| `s_janssen` | 20 | 1.68 (5.09 s) | 1.64 (2.96 s) | 1.66 (1.66 s) | 1.71 (1.27 s) |
| `s_swelldrag` | 20 | 1.41 (5.18 s) | 1.37 (2.91 s) | 1.41 (1.60 s) | 1.40 (1.29 s) |
| `s_st6` | 17 | 1.91 (8.66 s) | 1.84 (5.02 s) | 1.96 (2.81 s) | 1.97 (2.18 s) |
| `s_current` | 9 | 1.03 (8.62 s) | 1.02 (4.92 s) | 1.04 (2.76 s) | 1.01 (2.22 s) |
| `s_obstacles` | 15 | 1.29 (3.92 s) | 1.28 (2.28 s) | 1.30 (1.27 s) | 1.28 (1.02 s) |
| `s_setup` | 21 | 1.86 (6.51 s) | 1.72 (4.39 s) | 1.52 (3.23 s) | 1.30 (3.24 s) |
| `s_spherical` | 5 | 1.21 (4.15 s) | 1.20 (2.35 s) | 1.25 (1.31 s) | 1.29 (1.01 s) |
| `s_triad_spb` | 12 | 1.23 (15.39 s) | 1.14 (9.17 s) | 1.20 (5.09 s) | 1.21 (4.22 s) |
| `s_quad3_ftim` | 12 | 1.17 (7.90 s) | 1.14 (4.46 s) | 1.12 (2.67 s) | 1.18 (2.04 s) |
| `s_mdia` | 12 | 1.16 (10.02 s) | 1.16 (5.62 s) | 1.18 (3.09 s) | 1.20 (2.45 s) |
| `s_fric_madsen` | 12 | 1.25 (3.95 s) | 1.29 (2.14 s) | 1.25 (1.27 s) | 1.26 (1.01 s) |
| `s_fric_ripples` | 12 | 1.28 (3.97 s) | 1.33 (2.20 s) | 1.32 (1.23 s) | 1.34 (0.99 s) |
| `s_diffraction` | 12 | 1.09 (5.52 s) | 1.08 (3.18 s) | 1.15 (1.83 s) | 1.09 (1.49 s) |
| `n_sl` | 3 | 1.29 (5.29 s) | 1.35 (3.00 s) | 1.30 (1.73 s) | 1.34 (1.39 s) |
| `n_sl_current` | 10 | 1.03 (10.97 s) | 1.10 (6.06 s) | 1.06 (3.44 s) | 0.99 (2.77 s) |
| `n_sl_wlev_obst` | 10 | 1.21 (17.14 s) | 1.36 (9.40 s) | 1.28 (5.29 s) | 1.22 (4.21 s) |
| `n_bsbt` | 4 | 1.34 (4.15 s) | 1.34 (2.35 s) | 1.32 (1.35 s) | 1.27 (1.11 s) |
| `n_bsbt_wlev` | 4 | 1.23 (14.85 s) | 1.22 (8.32 s) | 1.24 (4.56 s) | 1.24 (3.69 s) |
| `n_mud` | 11 | 1.22 (17.12 s) | 1.31 (9.83 s) | 1.27 (5.91 s) | 1.19 (4.32 s) |
| `n_calm` | 7 | 1.36 (12.46 s) | 1.46 (7.72 s) | 1.40 (4.14 s) | 1.23 (3.72 s) |
| `n_calm_freeze0` | 7 | 1.39 (17.96 s) | 1.52 (10.19 s) | 1.50 (5.51 s) | 1.46 (4.46 s) |
| `n_spherical` | 5 | 1.25 (5.62 s) | 1.32 (3.25 s) | 1.27 (1.81 s) | 1.26 (1.47 s) |
| `n_out_fields` | 1 | 1.19 (7.21 s) | 1.23 (4.45 s) | 1.26 (2.99 s) | 1.16 (2.67 s) |
| `n_out_partitions` | 1 | 1.12 (10.12 s) | 1.17 (6.50 s) | 1.24 (4.54 s) | 1.33 (3.96 s) |
| `n_out_points` | 2 | 1.28 (5.54 s) | 1.29 (3.17 s) | 1.32 (1.82 s) | 1.08 (1.69 s) |
| `u_500` | 16 | 1.50 (5.19 s) | 2.20 (3.11 s) | 2.40 (1.73 s) | 2.48 (1.34 s) |
| `u_200` | 16 | 1.42 (32.19 s) | 2.16 (19.23 s) | 2.27 (11.07 s) | 2.22 (8.62 s) |
| `un_500` | 13 | 1.40 (4.17 s) | 2.19 (2.51 s) | 2.16 (1.55 s) | 2.22 (1.23 s) |

The branch is faster on every route except those with a current. The largest gains are on the
unstructured meshes (2.2 to 2.5 times on 2 to 6 workers, from the ready
queue of `ea1111f`), ST6 (1.8 to 2.0), set-up (1.9 on one worker, falling to 1.3 on
six), Janssen (1.6 to 1.7) and the calm sea (1.2 to 1.5). A run with a current
gains little or nothing (`s_current` 1.01 to 1.04, `n_sl_current` 0.99 to 1.10):
the sweep cache of `f83ab3a` is not used there, as its commit says.

### Each commit against its parent

| Commit | Deck | Route | 1 w | 2 w | 4 w | 6 w |
|---|---|---:|---:|---:|---:|---:|
| `c04cb8d` | `s_komen` | 15 | 1.13 (4.55 s) | 1.11 (2.58 s) | 1.12 (1.42 s) | 1.11 (1.17 s) |
| `c04cb8d` | `s_westhuysen` | 20 | 1.08 (6.52 s) | 1.10 (3.64 s) | 1.09 (2.07 s) | 1.08 (1.64 s) |
| `c04cb8d` | `s_obstacles` | 15 | 1.13 (4.67 s) | 1.08 (2.72 s) | 1.05 (1.57 s) | 1.12 (1.19 s) |
| `c04cb8d` | `n_sl` | 3 | 1.12 (6.07 s) | 1.11 (3.79 s) | 1.11 (2.03 s) | 1.06 (1.65 s) |
| `f83ab3a` | `s_komen` | 15 | 1.15 (3.93 s) | 1.20 (2.17 s) | 1.22 (1.26 s) | 1.16 (0.97 s) |
| `f83ab3a` | `s_current` | 9 | 0.99 (9.01 s) | 1.00 (5.08 s) | 1.03 (3.05 s) | 1.00 (2.27 s) |
| `f83ab3a` | `s_obstacles` | 15 | 1.18 (4.05 s) | 1.16 (2.23 s) | 1.17 (1.35 s) | 1.14 (1.05 s) |
| `f83ab3a` | `s_spherical` | 5 | 1.13 (4.09 s) | 1.14 (2.29 s) | 1.16 (1.27 s) | 1.14 (1.04 s) |
| `1d6976d` | `s_komen` | 15 | 1.01 (3.80 s) | 0.98 (2.17 s) | 0.97 (1.26 s) | 1.07 (0.98 s) |
| `1d6976d` | `s_westhuysen` | 20 | 1.13 (5.20 s) | 1.13 (2.87 s) | 1.13 (1.65 s) | 1.08 (1.34 s) |
| `1d6976d` | `s_janssen` | 20 | 1.53 (5.20 s) | 1.49 (2.94 s) | 1.40 (1.78 s) | 1.51 (1.30 s) |
| `1d6976d` | `s_swelldrag` | 20 | 1.17 (5.23 s) | 1.15 (2.91 s) | 1.13 (1.67 s) | 1.15 (1.30 s) |
| `d1db809` | `s_st6` | 17 | 1.74 (8.94 s) | 1.76 (5.06 s) | 1.79 (2.85 s) | 1.83 (2.24 s) |
| `ea1111f` | `u_500` | 16 | 1.30 (5.28 s) | 2.23 (3.01 s) | 2.19 (1.71 s) | 2.23 (1.34 s) |
| `ea1111f` | `u_200` | 16 | 1.31 (32.00 s) | 2.02 (18.88 s) | 1.98 (11.17 s) | 2.05 (8.64 s) |
| `ea1111f` | `un_500` | 13 | 1.32 (4.02 s) | 1.92 (2.51 s) | 1.95 (1.57 s) | 2.06 (1.21 s) |
| `36d71f7` | `n_sl` | 3 | 1.09 (5.57 s) | 1.22 (3.04 s) | 1.18 (1.71 s) | 1.18 (1.39 s) |
| `36d71f7` | `n_sl_current` | 10 | 1.06 (10.91 s) | 1.12 (6.28 s) | 1.03 (3.50 s) | 1.02 (2.77 s) |
| `36d71f7` | `n_sl_wlev_obst` | 10 | 1.11 (17.05 s) | 1.19 (9.68 s) | 1.18 (5.21 s) | 1.11 (4.23 s) |
| `36d71f7` | `n_bsbt` | 4 | 1.18 (4.27 s) | 1.19 (2.44 s) | 1.17 (1.39 s) | 1.16 (1.10 s) |
| `36d71f7` | `n_bsbt_wlev` | 4 | 1.12 (15.04 s) | 1.14 (8.36 s) | 1.10 (4.83 s) | 1.15 (3.61 s) |
| `36d71f7` | `n_mud` | 11 | 1.10 (17.37 s) | 1.26 (9.59 s) | 1.11 (5.69 s) | 1.11 (4.29 s) |
| `6cfde02` | `s_setup` | 21 | 1.64 (6.91 s) | 1.57 (4.54 s) | 1.46 (3.23 s) | 1.17 (3.34 s) |

Each commit gains on its own routes and costs nothing elsewhere that was
measured: `1d6976d` leaves Komen as it was (0.97 to 1.07 on `s_komen`),
`f83ab3a` leaves a run with a current as it was (0.99 to 1.03). The share
of set-up falls from 1.64 on one worker to 1.17 on six, because the
Gauss-Seidel part of SETUP2D stays serial.

### The fork against upstream and against itself before the speed work

`6cfde02` against upstream `43e9bbb` (`-O3`) and against the fork of
`e68e9be`. The option decks are left out here: in series A to D they ran
with `NPNTS=101`, so that every run made all 40 iterations (see below).
`s_mdia` has no upstream time: upstream aborts on it with more than one
thread.

| Deck | Route | 6cfde02, 1 w | ×upstream, 1 w | ×upstream, 6 w | ×e68e9be, 1 w | ×e68e9be, 6 w |
|---|---:|---:|---:|---:|---:|---:|
| `s_komen` | 15 | 3.87 s | 7.7 | 7.5 | 6.0 | 5.5 |
| `s_westhuysen` | 20 | 5.31 s | 6.4 | 6.0 | 5.0 | 4.7 |
| `s_janssen` | 20 | 5.24 s | — | 6.1 | 4.8 | 4.4 |
| `s_swelldrag` | 20 | 5.22 s | — | 6.1 | 4.9 | 5.3 |
| `s_st6` | 17 | 8.88 s | 6.9 | 6.6 | 5.7 | 5.1 |
| `s_current` | 9 | 8.86 s | 4.3 | 4.3 | 3.7 | 3.5 |
| `s_obstacles` | 15 | 4.01 s | — | 7.4 | 6.0 | 5.4 |
| `s_setup` | 21 | 6.94 s | 7.3 | 4.2 | 5.9 | 3.6 |
| `s_spherical` | 5 | 4.14 s | — | 7.1 | 5.8 | 5.4 |
| `s_triad_spb` | 12 | 15.81 s | — | 3.4 | 2.9 | 2.8 |
| `s_quad3_ftim` | 12 | 7.66 s | — | 3.1 | 2.8 | 2.7 |
| `s_mdia` | 12 | 9.88 s | — | — | — | — |
| `s_fric_madsen` | 12 | 3.96 s | — | 7.4 | 6.1 | 6.2 |
| `s_fric_ripples` | 12 | 3.95 s | — | 7.7 | 5.9 | 5.3 |
| `s_diffraction` | 12 | 5.47 s | — | 5.1 | 4.1 | 3.5 |
| `n_sl` | 3 | 5.35 s | 10.1 | 9.2 | 8.5 | 8.0 |
| `n_sl_current` | 10 | 10.87 s | — | 5.8 | 5.4 | 5.1 |
| `n_sl_wlev_obst` | 10 | 16.91 s | 9.1 | 8.9 | 8.0 | 7.7 |
| `n_bsbt` | 4 | 4.23 s | 10.5 | 9.8 | 8.4 | 7.8 |
| `n_bsbt_wlev` | 4 | 14.73 s | — | 8.1 | 7.1 | 7.0 |
| `n_mud` | 11 | 16.91 s | — | 11.6 | 11.4 | 10.7 |
| `n_calm` | 7 | 12.24 s | — | 10.2 | 11.8 | 10.3 |
| `n_calm_freeze0` | 7 | 17.81 s | — | — | — | — |
| `n_spherical` | 5 | 5.60 s | — | 8.6 | 8.6 | 7.3 |
| `n_out_fields` | 1 | 7.09 s | — | 6.7 | 7.0 | 5.6 |
| `n_out_partitions` | 1 | 9.93 s | 6.0 | 4.7 | 5.2 | 3.8 |
| `n_out_points` | 2 | 5.52 s | — | 8.7 | 8.4 | 7.9 |
| `u_500` | 16 | 5.29 s | 8.4 | 12.9 | 6.0 | 9.0 |
| `u_200` | 16 | 32.53 s | — | 16.7 | 6.0 | 8.3 |
| `un_500` | 13 | 4.14 s | — | 19.4 | 8.3 | 10.9 |

On one worker the fork is 4.3 to 10.5 times as fast as upstream (ten
decks), on six 3.1 to 19.4 times; against `e68e9be` 2.8 to 11.8 times.
Against upstream on six workers the smallest factors are those of the
triads SPB and FTIM with QUADRUPLET 3 (3.4 and 3.1), set-up (4.2), a
stationary current (4.3), the partitioned output (4.7) and diffraction
(5.1). Against `e68e9be` the same routes are lowest: the triads (2.8 to
2.9), a stationary current (3.5 to 3.7), diffraction (3.5 to 4.1), set-up
(3.6 on six workers) and the partitioned output (3.8 on six workers). The
largest factors are those of the unstructured meshes on six workers and of
nonstationary runs with a changing water level, mud or a calm sea (8 to
19).

### The options of the fork

In series A to D the option decks used `NPNTS=101`, which a run never
reaches, so all made 40 iterations and an option could not save any; those
times are left out. Series E ran them again with `NPNTS=99.5` and at most
100 iterations, `6cfde02` against `e399889`. The ratio of the plain deck
to the option, both with `6cfde02`:

| Deck | Iterations | Plain / option, 1 w | 2 w | 4 w | 6 w |
|---|---:|---:|---:|---:|---:|
| `s_stopc` (FREEZE on, the default) | 25 | 1 | 1 | 1 | 1 |
| `s_stopc_freeze0` | 25 | 1.02 | 1.02 | 1.03 | 0.98 |
| `s_anderson` | 18 | 1.01 | 0.99 | 0.96 | 0.91 |
| `s_coarse` | 51 (coarse and fine) | 0.86 | 0.79 | 0.82 | 0.78 |

On stationary Voordelta FREEZE leaves out at most 200 of the 18,471
points and so changes nothing; Anderson saves seven of 25 iterations, but
its iterations cost more, so the run takes as long; the coarse start
costs 14 to 22%. This is one deck, which converges in 25 iterations; it
says nothing about decks that converge slowly, where these options were
meant to help (`d596a10`, `d3c9260`, `ceb9d7a`). On the calm nonstationary
deck the calm-point test of FREEZE (`CALM_STENCIL`) does help: `n_calm`
takes 0.69 times as long as with `FREEZE 0` on one worker and 0.83 on six.

The branch against `e399889` on these decks:

| Deck | Route | 1 w | 2 w | 4 w | 6 w |
|---|---:|---:|---:|---:|---:|
| `s_stopc` | 14 | 1.31 (4.07 s) | 1.28 (2.17 s) | 1.30 (1.26 s) | 1.33 (0.99 s) |
| `s_stopc_freeze0` | 14 | 1.29 (3.98 s) | 1.31 (2.13 s) | 1.33 (1.22 s) | 1.29 (1.01 s) |
| `s_anderson` | 14 | 1.20 (4.04 s) | 1.20 (2.19 s) | 1.20 (1.32 s) | 1.19 (1.09 s) |
| `s_coarse` | 14 | 1.30 (4.74 s) | 1.27 (2.76 s) | 1.31 (1.53 s) | 1.31 (1.26 s) |

### Found on the way

- Upstream `43e9bbb` (OpenMP, `-O3`) aborts on `QUADRUPLET 4` (MDIA) with
  more than one thread and runs it on one. Reading the source: with MDIA,
  `SWCOMP` calls `FAC4WW` inside the parallel sweep, at every point and for
  every lambda, and `FAC4WW` writes the shared `PQUAD(1)` and
  `MSC4MI`…`MDC4MA` that the other threads use to size and index their
  arrays in `SWSNL4`. The fork computes these once before the sweep
  (`SNL4%cached_*`, since `0f9877e`) and runs the deck. Not yet a row in
  the bug-fix table.
- On `n_sl` the runs of one program lay within 8% of each other on every
  number of workers, in `e399889` (row pipeline) as in `6cfde02` (tile
  queue). The spread by a factor of two to four of the short deck
  `nonstat_sandl` (21 November) did not show on this longer deck.

The runs and summaries of every series are in
[windows/results/suite-2026-12-01/](windows/results/suite-2026-12-01/).

## The bin mask of the fast path, 3 December 2026

On the cached fast path of `SWOMPU` the mask of the bins of a sweep,
`ANYBIN`, was filled at every visit of a grid point (since `36d71f7`
without a current, since `5dfae33` with one). `7a8c171` fills it only for
the frequencies whose range changed since the previous point,
`603edc4` finds out with one pass over the ranges whether anything
changed, and `935a6a3` makes the comparison of the common case in `SWOMPU`
itself, so that a deck without a current no longer calls the routine.

**What it costs now, counted.** Instructions with callgrind on `s_komen`
and `s_current` cut to six iterations (`NUMERIC STOPC STAT MXITST=6`), one
thread, the OpenMP Release build with LTO of gfortran 16.2 under WSL;
`hs.blk` of a deck is the same file for every source.

| Source | `s_komen` | `s_current` | `SWOMPU` and the mask routine on `s_current` |
|---|---:|---:|---:|
| as timed on 2 December, which never filled the mask (the build `03307e7`, see [../doc/history.md](../doc/history.md)) | 15.4079e9 | 26.5945e9 | 506e6 |
| `7a8c171` | | 26.7845e9 | 686e6 |
| `603edc4` | 15.4326e9 | 26.6926e9 | 595e6 |
| `935a6a3` | 15.4196e9 | 26.6836e9 | 589e6 |

`935a6a3` also gives `RDFSIN` its size as an argument again, which BF-79
had replaced by the shape of the caller; that put the stack frames of
`SWOMPU` and `SOURCE` back at those of 2 December. Above that source the
run now takes 0.08% more instructions without a current and 0.34% more
with one, of which 0.29% is the mask for a range per frequency. The rest
is in how the compiler builds loops that no fix touched.

**Timed under Windows**, as in "How it was measured" above: the
performance cores (logical CPUs 12, 14, 16, 18, 10 and 0), MSYS2 gfortran
16.2, Release with OpenMP and LTO, the two programs of a series in turn,
on mains power, background load 4 to 5% in the median. The runs are in
`windows/results/bin-mask-2026-12-03`. These series ran the source of
`7a8c171` (series A and B a build in which the routine looked at two
pointers before the comparison of the common case); `603edc4` and
`935a6a3` were not timed under Windows.

Series A, against `10acd3a`, which fills the mask at every visit. Factor
of the medians of three runs, with the time of `7a8c171`:

| Deck | 1 w | 2 w | 4 w | 6 w |
|---|---:|---:|---:|---:|
| `s_komen` | 1.02 (3.98 s) | 1.05 (2.14 s) | 1.02 (1.27 s) | 1.04 (1.00 s) |
| `s_westhuysen` | 1.05 (5.00 s) | 1.06 (2.62 s) | 1.02 (1.54 s) | 1.02 (1.26 s) |
| `s_janssen` | 1.04 (5.26 s) | 1.02 (2.98 s) | 1.02 (1.68 s) | 1.00 (1.37 s) |
| `s_obstacles` | 1.00 (4.12 s) | 1.04 (2.24 s) | 1.05 (1.29 s) | 1.00 (1.08 s) |
| `s_spherical` | 1.06 (4.10 s) | 1.00 (2.37 s) | 1.03 (1.33 s) | 1.04 (1.06 s) |
| `n_sl` | 1.01 (5.28 s) | 1.03 (2.91 s) | 1.00 (1.68 s) | 1.01 (1.35 s) |
| `n_bsbt` | 1.04 (4.20 s) | 1.06 (2.40 s) | 1.08 (1.36 s) | 0.98 (1.17 s) |
| `s_current` | 1.01 (6.89 s) | 1.03 (3.81 s) | 1.01 (2.21 s) | 1.02 (1.72 s) |
| `n_sl_current` | 1.02 (8.99 s) | 1.00 (5.15 s) | 1.02 (2.89 s) | 1.04 (2.29 s) |

On average 1.028 times as fast without a current and 1.018 with one.

Series D, against a build of `7a8c171` that does not fill the mask at
all, which is right only where nothing reads it. Mean and standard error
of the factor over twelve pairs of runs (eight for the decks with a
current):

| Deck | 1 w | 4 w |
|---|---:|---:|
| `s_komen` | 1.006 ± 0.013 | 0.996 ± 0.013 |
| `n_sl` | 0.994 ± 0.008 | 0.987 ± 0.018 |
| `s_current` | 0.990 ± 0.007 | 1.009 ± 0.015 |
| `n_sl_current` | 0.963 ± 0.021 | 1.010 ± 0.011 |

So the mask itself no longer shows in the time of a run.

Series C, against the build of 2 December (`03307e7`), twelve pairs:

| Deck | 1 w | 4 w |
|---|---:|---:|
| `s_komen` | 0.987 ± 0.005 | 1.007 ± 0.032 |
| `s_spherical` | 0.995 ± 0.013 | 1.010 ± 0.012 |
| `n_sl` | 0.985 ± 0.005 | 1.002 ± 0.013 |
| `s_current` | 0.985 ± 0.003 | 0.969 ± 0.008 |

On one worker `7a8c171` is 1 to 1.5% slower than the source of 2
December, and on `s_current` on four workers 3%; without a current there
is no difference on four workers. Series D shows that this is not the
mask. Between the two sources lie the other additions that
[../doc/history.md](../doc/history.md) lists for that build and the fixes
BF-77 to BF-84; which of them it is was not looked into. Series B is the
same comparison on all nine decks with five runs.

**What this round taught about measuring.** A difference of 1 to 3% sits
at the edge of what timing whole runs resolves: these series took five
builds and two hours. The instruction count above took a few minutes,
does not vary from run to run, and names the routine. For one change on
the fast path, count first; time a bundle once at its end. A count is
not a time, though: `direction_segments` without its two integer
divisions was tried on top of `603edc4` (one thread, `s_current`, six
iterations); the routine then no longer fits into its callers, the count
rose to 26.922e9, and the fastest of twelve runs under WSL took 1.86 s
against 1.79 s for `7a8c171`. It was left out. So was the dry-point test
of `SPROSD` (BF-82) split in two, tried on top of `935a6a3`: the count of
`SPROSD` did not move, and a loop of `SPROXY` that nothing had touched
took 7.7e6 more instructions on `s_komen`.

## Copying the DIA work spectrum, 3 December 2026

`ae8b3ff` copies groups of neighbouring directions into contiguous frequency
columns of the DIA work spectrum. On the six-iteration `s_komen` and
`s_current` decks, Callgrind counted 3.8% and 2.5% fewer instructions in the
whole run against `6f593e4`. The Hsig blocks were byte-identical. The quick
check passed all 85 selected CTests and gave byte-identical output on its
eight decks at one and four threads.

On native Windows, the table gives median times in seconds from `935a6a3`
to `ae8b3ff`. Both builds used MSYS2 gfortran 16.2, Release with OpenMP and
LTO. The runs alternated between builds with one worker per performance
core, on logical CPUs 12, 14, 16, 18, 10 and 0, in that order. There were
three runs per build except where marked, which had seven. The output
checksums matched throughout. Background load varied during the series.

| Deck | 1 worker | 2 workers | 4 workers | 6 workers |
|---|---:|---:|---:|---:|
| `s_komen` | 3.955 → 3.832 | 2.167 → 2.103 (7) | 1.252 → 1.203 | 0.996 → 0.980 (7) |
| `s_current` | 6.736 → 6.609 | 3.829 → 3.752 | 2.166 → 2.149 | 1.710 → 1.671 |
| `n_sl_current` | 9.233 → 8.993 | 5.229 → 4.869 | 2.955 → 2.827 (7) | 2.305 → 2.270 (7) |

The seven-run series were repeats of settings where the first comparison
had given a higher median for the new build. The first medians went from
2.136 to 2.142 and 1.037 to 1.092 s on `s_komen` at two and six workers,
and from 2.813 to 2.824 and 2.252 to 2.292 s on `n_sl_current` at four and
six workers.

Two checks on `s_current` used the same pinning and three runs per build.
Against the build timed on 2 December (`03307e7`), `935a6a3` went from 7.105
to 7.164 s at one worker and from 2.125 to 2.191 s at four. Splitting the
old-depth and new-depth tests in `SPROSD` on top of `935a6a3` went from
7.119 to 6.924 s at one worker and from 2.157 to 2.187 s at four. The output
checksums matched. A separate set of five pairs at four workers compared
`ae8b3ff` directly with the 2 December build. The medians went from 2.237
to 2.308 s and the paired changes ranged from 5.4% shorter to 7.1% longer.

## The tile size of the OpenMP wavefront, 3 December 2026

A VTune profile of Voordelta on four threads (commit `10acd3a`, under
Windows) showed that the threads used 3.1 of the 4 cores. About 0.5 s of
the 4.9 s of processor time went into the loop where a thread waits for a
ready tile, and about as much into the barrier at the end of a sweep. On a
grid of 131 by 141 points the tiles were 8 by 8 (7 by 7 on six threads),
so a sweep was a chain of some 34 tiles that must be done one after the
other, against about 9 ms of work per thread per sweep: at the start and
at the end of a sweep there are too few ready tiles to keep every thread
busy.

A probe build (`23ace1f`, which reads the tile size from `SWAN_TILE`) was
timed on the performance cores, five runs per tile size in a new random
order each time; the table gives the medians. "Formula" is the tile size
of `10acd3a`: `MAX(4, MIN(8, N/(3*threads)))` per direction.

| Deck | Threads | Formula | 4 by 4 | 3 by 3 |
|---|---:|---:|---:|---:|
| Voordelta, stationary (131 by 141) | 4 | 1.31 s | 1.29 s | 1.25 s |
| | 6 | 1.06 s | 0.99 s | 0.96 s |
| `n_sl`, nonstationary, same grid | 2 | 2.94 s | 2.94 s | 2.98 s |
| | 4 | 1.72 s | 1.64 s | 1.69 s |
| | 6 | 1.39 s | 1.25 s | 1.25 s |
| Operational so-rp, 10 iterations (249 by 578) | 4 | 6.88 s | 6.94 s | 6.94 s |
| | 6 | 5.01 s | 5.01 s | 5.03 s |

Tiles of 5, 6 and 8 points on Voordelta and of 6 and 8 points on so-rp lay
between these. Small tiles shorten the chain and cost nothing measurable
on the large so-rp grid, where 4 by 4 gives some 9,000 tiles per sweep;
3 by 3 is a little slower on two threads. So the sweep now uses tiles of
4 by 4 on every grid. Within one deck the output was byte-identical for
every tile size and thread count, as it must be: every point still waits
for its upwind neighbours. The script is
[`windows/tile_size_2026_12_03.ps1`](windows/tile_size_2026_12_03.ps1) and
the runs are in
[`windows/results/tile-size-2026-12-03/`](windows/results/tile-size-2026-12-03/).

## On a 16-core Linux server, 10 December 2026

All other times in this file come from a laptop with six fast cores. Here
the fork and upstream ran on a Linux server with one Intel Xeon Gold 6444Y:
16 cores (32 threads with hyperthreading), up to 4.0 GHz, 45 MB of L3
cache. The question was whether the lead of the fork holds on more cores,
and how each program gains from them.

### How it was measured

- **Programs.** The fork at `1daad6e`, Release with link-time optimisation,
  without profile-guided optimisation; upstream at `43e9bbb`. Both built
  under Linux with gfortran 16.2 at `-O3`, with OpenMP, statically linked
  and for any x86-64 processor. Apart from the source, only the link-time
  optimisation of the fork's Release build differs.
- **Four models**, each taking another route through the code:
  - Eastern Scheldt: the corrected so-rp template at the reference
    condition (20 m/s from 310°, NAP +3.00 m, barrier open); stationary, on
    a curvilinear grid of 249 × 578 points.
  - Columbia River: for each hour a chain of four nested stationary decks;
    the first 3 of its 21 hours, so 12 runs. The time is their sum.
  - La Parguera, Puerto Rico: 12 hours nonstationary, 24 steps of 30
    minutes, on a curvilinear grid of 284 × 450 points.
  - Voordelta: stationary, on an unstructured mesh of 114,426 vertices.
- **In turn.** For each model and thread count the fork ran first and then
  upstream, one run each. One thread per core (`OMP_PLACES=cores`,
  `OMP_PROC_BIND=close`).
- **Two series.** In the first series, in the afternoon, the runs on one
  thread of the Eastern Scheldt and Columbia River overlapped with other
  jobs on the shared server. They came out too slow: the fork by 82% and
  14%, upstream by 7% and 9%. That made the fork look 6.9 times as fast on
  4 cores as on one, which cannot be. The table below is the second
  series, from 17:35 to 19:01. Its runs on 4, 8 and 16 threads agree with
  those of the first series within 2%. The 1-minute load average before a
  run in the second series goes up to 12.7, but that is the tail of the
  16-thread run just before it; the average lags by about a minute.

The script is [`linux-server/run_speed.sh`](linux-server/run_speed.sh);
the times of both series, with the load before each run and the number of
iterations of the second series, are in
[`linux-server/results-2026-12-10.csv`](linux-server/results-2026-12-10.csv).

### The times

| Model | Threads | Upstream (s) | Fork (s) | Fork faster by | Fork against 1 thread | Upstream against 1 thread |
|---|--:|--:|--:|--:|--:|--:|
| Eastern Scheldt | 1 | 928.4 | 71.6 | 13.0× | 1.0× | 1.0× |
| Eastern Scheldt | 4 | 237.9 | 18.9 | 12.6× | 3.8× | 3.9× |
| Eastern Scheldt | 8 | 120.6 | 9.9 | 12.2× | 7.2× | 7.7× |
| Eastern Scheldt | 16 | 62.5 | 5.8 | 10.7× | 12.3× | 14.9× |
| Columbia River | 1 | 1521.2 | 135.6 | 11.2× | 1.0× | 1.0× |
| Columbia River | 4 | 391.0 | 40.6 | 9.6× | 3.3× | 3.9× |
| Columbia River | 8 | 200.9 | 24.7 | 8.1× | 5.5× | 7.6× |
| Columbia River | 16 | 106.4 | 17.2 | 6.2× | 7.9× | 14.3× |
| La Parguera | 1 | 316.3 | 39.5 | 8.0× | 1.0× | 1.0× |
| La Parguera | 4 | 82.7 | 10.7 | 7.8× | 3.7× | 3.8× |
| La Parguera | 8 | 42.8 | 5.8 | 7.4× | 6.9× | 7.4× |
| La Parguera | 16 | 22.9 | 3.4 | 6.8× | 11.7× | 13.8× |
| Voordelta | 1 | 319.5 | 28.4 | 11.2× | 1.0× | 1.0× |
| Voordelta | 4 | 155.5 | 8.4 | 18.4× | 3.4× | 2.1× |
| Voordelta | 8 | 113.3 | 4.9 | 22.9× | 5.7× | 2.8× |
| Voordelta | 16 | 88.0 | 3.3 | 26.9× | 8.7× | 3.6× |

### What it shows

- On one core the fork is 8 to 13 times as fast as upstream. On 16 cores
  it is 6 to 27 times as fast.
- On the three structured grids upstream gains more from extra cores: on
  16 cores it runs 14 to 15 times as fast as on one, the fork 8 to 12
  times. Columbia River gains the least for the fork (7.9 times against
  14.3). Why was not measured. A likely reason is that the fork does much
  less work per grid point, so the parts that do not shrink with more
  threads weigh more: the waiting at the end of a sweep, reading input and
  writing output, and for Columbia River the start of 12 short runs. A
  profile on the server would tell.
- On the Voordelta mesh it is the other way round. Upstream gets 2.1 times
  as fast on 4 cores and 3.6 times on 16; the fork 3.4 and 8.7 times. The
  lead of the fork grows from 11 times on one core to 27 times on 16.
- **Output.** In both series the fork gave one output for each model, at
  every thread count, identical to the bit to a reference made on the
  machine that built the programs (4 threads). Upstream gave one output
  for each of the three structured grids, but four different outputs on
  the Voordelta mesh, once with 21 iterations instead of 20 (BF-17).
- There was one run per configuration. The differences between the models
  are much larger than the spread between the two series, but a
  difference of a few percent in one row is not to be read.

## Windows against Linux

The Windows build does not give the output of the Linux build bit for bit.
On `examples/quick_test` and on the Hsig block of the so-rp physics deck
the files are identical. On Voordelta 989 of the 18,471 Hsig values differ,
by up to 2.3 mm; on ST6, Hsig differs by up to 0.4 mm. The cause is the
run-time library: the Windows library rounds `exp`, `tanh`, `cos`, `sin`,
`log`, a real power and `acos` differently from glibc in the last bit
(`windows/libm`: between 71 and 2414 of 100,000 arguments per function;
`sinh`, `sqrt` and `atan2` agree). Voordelta's iteration does not settle,
so one different bit grows to a millimetre. The stored references and the
gates are those of gfortran 16.2 under Linux.

## Repeating the measurement

Under Windows with MSYS2 (packages `mingw-w64-ucrt-x86_64-gcc-fortran`,
`-cmake`, `-ninja`, and `-msmpi` with Microsoft's MS-MPI runtime for the MPI
builds). The scripts in `windows/` use the directories of the machine they
ran on: `C:\swan-win-perf\final-round` for this round, with the source of
the fork in `src\final`, that of `e68e9be` in `src\e68e9be` and the decks in
`decks\`; `C:\swan-win-perf\upstream-vergelijking` for the measurement
script and the Voordelta deck; and `C:\swanuvgl` for upstream. The upstream
source must lie on a path without a hyphen, because its `switch.pl` reads
every argument with a hyphen as an option and never ends.

- `windows/build.cmd NAME` builds one program (`final_omp`, `final_serial`,
  `final_mpi`, `old_omp`, ..., `probe`, `pgo_gen`, `pgo_use`).
- `windows/run_A.sh` to `run_DEF.sh` run the series, called from WSL; each
  series is one call of `speed_vs_upstream.ps1`, which has a help text.
- `windows/concurrent.ps1` runs the independent serial runs,
  `windows/probe.cmd` the build with the timers, `windows/run_F.cmd` and
  `compare_F.py` the comparison with Linux output.
- `windows/collect_results.py` gathers the timings of all series into
  `results/series.json`.
- `windows/sweep_2026_11_17.ps1` runs the series of 17 and 18 November
  2026 and says which directories and builds it expects; their timings
  are in `results/series-2026-11-17.json` and, for the rotation commit,
  `results/series-2026-11-18.json`.
- `windows/sweep_2026_11_21.ps1` runs the series of the commits of 21
  November 2026 (`results/series-2026-11-21.json`).
- `windows/full_round_2026_11_21.ps1` and its second pass run the whole
  round of 21 November 2026; `windows/build_full_round.cmd` builds the
  programs that `build.cmd` does not, and says how upstream gets its MPI
  build. The scripts name the directories and the decks they expect; the
  operational so-rp deck needs the grid and the bottom of `so-rp_swan/`,
  which are not in git.
- `windows/full_round_2026_11_22_third_pass.ps1`,
  `windows/stack_trial_2026_11_22.ps1` and `windows/round_2026_11_22.ps1`
  run the series of 22 November 2026 (see "The array that was made at
  every visit").
- `windows/round_2026_11_23.ps1` and `windows/sorp_2026_11_23.ps1` run the
  round of 23 November 2026, `windows/build_2026_11_23.cmd` builds the
  fork for it, and `windows/build_candidates_2026_11_23.ps1` times the other
  builds of "The fastest build" (built with
  `windows/build_candidates_2026_11_23.cmd`,
  `windows/build_pgo_2026_11_23.ps1` and
  `windows/build_unsafe_2026_11_23.cmd`). They expect the measurement
  script, the decks and upstream where `full_round_2026_11_21.ps1` has
  them, and the fork in `m1123` beside them. `windows/checks_2026_11_23.ps1`
  runs the checks of that round, one part per question, and
  `windows/cpu_probe_2026_11_23.ps1` the probe of the processor time;
  `windows/build_stack_2026_11_23.cmd` builds the trial with
  `-fstack-arrays`, `windows/build_tiled_sl_2026_11_23.cmd`,
  `windows/build_heap_2026_11_23.cmd` and
  `windows/build_heap_tiled_sl_2026_11_23.cmd` the trials of the S&L tiles
  and of the heap change (`windows/tiled_sl.patch` on `d596a10`; the heap
  change is commit `c6a914f`).
- `windows/build_nonstat_opt123.cmd` and `windows/bench_nonstat_opt123.ps1`
  build and time commit `22fedc8` against upstream `43e9bbb` and `14c4d25`
  (`pr1123`) on the Puerto Rico 12-hour deck and the two Voordelta
  nonstationary decks, at 1, 2, 4 and 6 workers.
- `windows/build_timg_1124.cmd` and `windows/bench_timg_1124.ps1` build
  upstream `43e9bbb`, `14c4d25` and `22fedc8` with their timers and time
  the spectral solve on the Puerto Rico 12-hour deck on one thread.

- `linux-server/run_speed.sh` runs the series of 10 December 2026 on a
  Linux machine. It expects the programs in `bin/fork/swan` and
  `bin/upstream/swan` and the decks in `models/<model>/` beside it; `-h`
  lists the options. The decks of the Eastern Scheldt need the grid and
  the bottom of `so-rp_swan/`, which are not in git.

`benchmark_parallel.py` and `residual_cost.py` in this directory do the same
kind of measurement under Linux, pinned to CPU numbers. Use them to compare
two builds on the same machine, not for an absolute time.
