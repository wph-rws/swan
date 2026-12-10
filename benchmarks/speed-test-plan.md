# Test plan: a speed deck for every route the speed work changed

Written on 1 December 2026 at commit `e399889`, and extended the same day at
`6cfde02`, after the eight commits of 30 November and 1 December
(`c04cb8d` to `6cfde02`) were merged.

## Why

Between 13 November and 1 December 2026 about forty commits made SWAN
faster. Each one was timed once, on the decks at hand that day. That leaves
three gaps:

- **Not repeatable.** The timings come from a script per day
  (`benchmarks/windows/round_*.ps1`, `bench_*.ps1`) with directories on
  one laptop. Several decks were written for the occasion and are not in
  git: the output decks of `8586b3b`, the spherical Voordelta deck of
  `52270ec`, and the decks of the commits of 30 November and 1 December.
- **Not on the right platform.** Some routes were timed only under WSL
  (`22bc76d`, `8586b3b`, `52270ec`, and all eight commits of 30 November
  and 1 December, which were also built without LTO), or only as
  processor time on a busy machine (the calm points of `52270ec`).
- **Not at all, or too short to tell.** Spectral partitioning was not run
  by any deck in the repository. Hybrid MPI+OpenMP has no deck and no
  test. The default physics of 41.51 (Van der Westhuysen) was never timed,
  because the Voordelta deck uses Komen. Several timed decks take 0.1 to
  0.5 s; on four threads their runs spread by a factor of two to six, so
  they show nothing (speed-vs-upstream.md, "Other routes").

The aim is one fixed set of decks, one script and one table. Then the gain
of every route can be stated against upstream and against the fork before
the speed work, the share of each commit can be stated against the commit
before it, and both can be repeated after the next change.

## What a speed deck must be

1. **One route per deck.** The deck takes the route it is meant for, and
   keeps the rest plain, so the time is mostly that route.
2. **Long enough.** 5 to 30 s on one performance core with the current
   fork. A deck that takes a few tenths of a second measures start-up and
   noise.
3. **In git.** `benchmarks/speed_decks.py` writes every deck from files in
   the repository: the Voordelta example, the data files in
   `benchmarks/windows/decks`, and the mesh generator of
   `examples/voordelta_unstructured`. The decks that need data from
   outside (the operational so-rp deck, the so-rp storm hour, Puerto Rico,
   Columbia River) stay where they are and are listed separately.
4. **Runs on upstream as well.** The deck uses no command that only the
   fork knows, so the factor against upstream `43e9bbb` can be given.
   Options that only the fork has (FREEZE, Anderson, coarse start) are
   timed on against off in the fork itself; the manifest says which.
5. **Proven to take its route, once.** When a deck is added, one run shows
   that it is accepted by the fork and by upstream and writes its output,
   and where the route is a branch inside a routine, one coverage run of
   that deck alone shows that the branch is reached. This is done once per
   deck, not per measurement.

## The routes

Priority 1: the route has no timing that can be repeated, or none at all.
Priority 2: a timing exists, but on a deck that is too short or not in
git. Priority 3: already timed well; it stays in the set as a fixed point.
The decks are those of `benchmarks/speed_decks.py --list`.

| # | Route | Commits | What exists now | Decks | Prio |
|---|---|---|---|---|---|
| 1 | Output quantities and spectral partitioning (`SWOEXA`, `SWOEXF`, `SWPARTMD`, `PTMEAN`) | `8586b3b` | WSL timings on decks outside git; no deck in the repo asked for partitions | `n_out_fields` (12 quantities incl. FORCE and TRANSP), `n_out_partitions`, both every 3 minutes. NetCDF output needs a netCDF build under Windows, which MSYS2 has not got here; it is left out | 1 |
| 2 | Parallel interpolation of output points (`SWIPOL`, 256 points or more) | `8586b3b` | Not timed apart | `n_out_points`: 1,000 points between the grid points | 1 |
| 3 | The OpenMP sweep of a nonstationary S&L run. Since `36d71f7` S&L uses the tile queue, not the row pipeline | `beeafae`, `22bc76d`, `36d71f7` | `nonstat_sandl` spread by a factor of 2 to 4 on 2 to 6 threads in every build since `eac0131`, unexplained, on the row pipeline | `n_sl` (30 steps); see whether the spread is gone with the tiles | 1 |
| 4 | Nonstationary BSBT | `5e6a049`, `22bc76d`, `36d71f7` | Timed only on the so-rp storm hour, which needs the so-rp grid outside git | `n_bsbt`, `n_bsbt_wlev` | 1 |
| 5 | Spherical coordinates (`st_cos`, SIMD advection, `DSPHER`) | `52270ec` | WSL only, on a 131 × 141 deck outside git | `s_spherical`, `n_spherical`: Voordelta's bottom on a grid of longitude and latitude | 1 |
| 6 | Hybrid MPI+OpenMP (per-row tags, MPI from worker threads) | `52270ec` | WSL only (Voordelta, ms per iteration); no test | `s_komen` on 2 × 3 and 3 × 2 against 6 threads and 6 processes. First check whether MS-MPI gives `MPI_THREAD_MULTIPLE`; without it SWCOMP stops, and this route is timed under WSL with OpenMPI (see "How to measure") | 1 |
| 7 | Calm points in a nonstationary run (`CALM_STENCIL`, nonstationary FREEZE) | `52270ec` | Processor time on a busy machine | `n_calm` (no wind, waves come in at the west side) against `n_calm_freeze0` | 1 |
| 8 | MPI: halo batching, edge points only | `8e293ac`, `52270ec` | Timed on Voordelta with MS-MPI | `s_komen` and `n_sl` on 2, 4 and 6 processes | 2 |
| 9 | Stationary runs with a current (`SWSIP` packed block, `SPROSD`, `STRSSI`); such a run does not use the sweep cache of `f83ab3a` | `70e397a`, `22fedc8` | `current_strong` takes 0.23 s | `s_current` | 2 |
| 10 | Nonstationary S&L with a changing water level, obstacles and a current; dispersion cache with DYNDEP; `SWSIP` paths; the sweep cache in nonstationary runs | `22fedc8`, `22bc76d`, `8ca311f`, `5e6a049`, `36d71f7` | `voordelta_nonstat_wlev` and `_current` in `benchmarks/windows/decks`, timed under Windows on 25 and 27 November | `n_sl_current`, `n_sl_wlev_obst` | 2 |
| 11 | Mud layer with a changing depth (the cache exception in `FAC3WW`) | `22bc76d` | Not timed | `n_mud` | 2 |
| 12 | Secondary physics: triads SPB and FTIM, QUADRUPLET 3 and 4, friction Madsen and ripples, `DIFPAR` | `52270ec` | WSL factors on the example decks, which are short | `s_triad_spb`, `s_quad3_ftim`, `s_mdia`, `s_fric_madsen`, `s_fric_ripples`, `s_diffraction`, all on the Voordelta grid | 2 |
| 13 | Unstructured grids, nonstationary | `eac0131`, `d1325b3`, `ea1111f` | `examples/nonstationary/unstructured` is short | `un_500`: the 500 m Voordelta mesh, 10 steps | 2 |
| 14 | Options of the fork: FREEZE (on by default), Anderson, coarse start | `d596a10`, `d3c9260`, `ceb9d7a` | Gains measured when they went in | `s_stopc` against `s_stopc_freeze0`, `s_anderson`, `s_coarse`; check that an option that is off costs nothing on 6 threads | 2 |
| 15 | Structured stationary core: sweep, DIA, Komen, the sweep cache over iterations, and the points that leave that cache | most commits, `c04cb8d`, `f83ab3a` | Voordelta and so-rp physics, timed often | `s_komen` (takes the cache), `s_obstacles` (obstacle points leave it) | 3 |
| 16 | Unstructured stationary, including the OpenMP ready queue | `eac0131`, `d1325b3`, `ea1111f` | `voordelta_unstructured`, 46 s | `u_500` (about 18,000 vertices), `u_200` (114,426 vertices) | 3 |
| 17 | ST6 | `eac0131`, `d1db809` | `examples/source_terms_st6`, small | `s_st6`: ST6 on the Voordelta grid | 2 |
| 18 | Large pages for the spectra | `3d9e2e8` | Not timed; asked for only under Linux | `u_200` under WSL, with and without large pages (see "How to measure") | 2 |
| 19 | Decks with data outside git: operational so-rp, so-rp storm hour (BSBT and S&L), Puerto Rico, Columbia River | many | Timed, scripts in `benchmarks/windows` | Keep as a separate list; run them only for a full round | 3 |
| 20 | Van der Westhuysen (the default of 41.51), Janssen and swell drag (`SWIND5`, `SWCAP` IWCAP=7, `SWIND4`, `WINDP1`) | `1d6976d` | WSL only, on decks outside git | `s_westhuysen`, `s_janssen`, `s_swelldrag` | 1 |
| 21 | Wave-induced set-up (`SETUPP`, `SETUP2D`, the caches kept on with set-up) | `6cfde02` | WSL only, on decks outside git; no deck in the repo timed it | `s_setup` | 1 |
| 22 | Unstructured with MPI and METIS: one exchange per iteration instead of one per bin | `ea1111f` | WSL only | `u_500` and `u_200` on 2, 4 and 6 processes. MSYS2 here has no METIS: install `mingw-w64-ucrt-x86_64-metis`, or leave the route out under Windows and say so | 2 |
| 23 | Curvilinear grids: DCTA triads, BKD breaking and dissipation output, curvilinear 500-point interpolation (`CVMESH`), nonstationary `DYNDEP` S&L sweep cache and AVX2 kernels | `sorp_grid_type` | Timed under Windows on 1, 2, 4 and 6 P-cores | `c_triad_dcta`, `c_bkd_dissip`, `cn_sl_wlev_out` | 1 |

Not in the plan: the exact quadruplets and QCM, whose routes were not
sped up (Areas 5 and 6 of
[doc/speed-opportunities.md](../doc/speed-opportunities.md)). A deck for
each can be added as a baseline when that work starts.

## Whose gain is it

A route is often changed by several commits, by different agents, in
turn. The suite against upstream and against `e68e9be` gives the gain of
all of them together. The share of one commit is the commit against its
parent, on the decks of its own routes. That is the second kind of round.

For the commits of 30 November and 1 December, each commit is one
area, so the pairs are clean:

| Commit | Area | Decks |
|---|---|---|
| `c04cb8d` | stationary sweep kernels, DIA | `s_komen`, `s_obstacles`, `s_westhuysen`, `n_sl` |
| `f83ab3a` | sweep cache over the iterations of a stationary run | `s_komen`, `s_obstacles`, `s_current`, `s_spherical` |
| `1d6976d` | Westhuysen, Janssen, swell drag | `s_westhuysen`, `s_janssen`, `s_swelldrag`, `s_komen` |
| `d1db809` | ST6 | `s_st6` |
| `ea1111f` | unstructured: OpenMP ready queue, parallel stop test, MPI exchange | `u_500`, `u_200`, `un_500` |
| `36d71f7` | nonstationary: S&L on the tile queue, cache in nonstationary runs | `n_sl`, `n_sl_current`, `n_sl_wlev_obst`, `n_bsbt`, `n_bsbt_wlev`, `n_mud` |
| `6cfde02` | set-up | `s_setup` |

And the whole branch: `6cfde02` against `e399889` on every deck.

For the earlier commits, where work of several agents was merged into one
commit, the same pairs give the gain of the work as it went in, not of the
first form of any one agent.

## How to measure

As in AGENTS.md ("How to time") and
[speed-vs-upstream.md](speed-vs-upstream.md):

- Under Windows, on the performance cores, on 1, 2, 4 and 6 workers, each
  on a core of its own; never 8.
- WSL only where Windows cannot run the route: the large pages (route 18),
  which exist only under Linux, and hybrid MPI+OpenMP (route 6) if MS-MPI
  does not give `MPI_THREAD_MULTIPLE`. Such a time compares builds under
  WSL with each other, never with a Windows time. It is reported with the
  word WSL beside it, with `taskset` pinning, and with the run of the
  other build in turn on the same CPUs.
- The default Release build (with LTO), as users get it.
- Three programs per deck: upstream `43e9bbb` at `-O3`, the fork before the
  speed work (`e68e9be`), and the fork under test. For the share of one
  commit, the commit before it.
- Programs in turn, alternating which goes first; the median of three runs.
- A quiet machine on mains power, checked before and after; say so when
  that was not possible.
- Every run records a checksum of its output, so a speed gain is never
  reported for a run that computed something else without that being
  seen; the size of a difference is judged by `scripts/quick_check.py`.

## The tools

1. `benchmarks/speed_decks.py OUTDIR` writes the decks and
   `OUTDIR/manifest.json`: per deck the route, the commits, the output
   files, whether upstream can run it, and for an option the deck it is set
   against.
2. `benchmarks/windows/speed_suite.ps1` runs a set of decks of the manifest
   for two programs, in turn, through `speed_vs_upstream.ps1`, and writes
   one summary per deck.
3. `benchmarks/speed_suite_report.py` turns the summaries of a round into
   one table: per deck the medians and the factor at each number of
   workers, and whether all runs gave the same answer.

## Cost

With three runs, two programs and four worker counts, a deck of 5 to 30 s
on one core costs one to three minutes. The suite of 34 decks against one
other build takes about an hour and a half; against upstream, which is
three to seven times slower, on 1 and 6 workers only, about as long. The
pairs of the seven commits of 30 November and 1 December take about an
hour. A round of the whole suite belongs at the end of a bundle of speed
work, not after each step.

## The first round, night of 1 to 2 December 2026

Series A to E of
[windows/round_suite_2026_12_01.ps1](windows/round_suite_2026_12_01.ps1)
took from 23:05 to 04:57, about six hours, longer than estimated above,
because upstream and `e68e9be` take 3 to 19 times as long as the fork.
The results are in [speed-vs-upstream.md](speed-vs-upstream.md), "The
speed suite, night of 1 to 2 December 2026". Still open after it:

- Several decks take less than 5 s on one core under Windows; make them
  longer (more iterations or time steps) before the next round.
- The option decks first used `NPNTS=101`, so an option could not save
  iterations; they now stop at 99.5% of the points. They converge in 25
  iterations, which leaves FREEZE, Anderson and COARSE little to do; a
  slowly converging deck is needed to show what these options are for.
- Routes 6 (hybrid MPI+OpenMP), 8 and 22 (MPI), 18 (large pages) and 19
  (decks outside git) were not run in this round.
- Upstream aborts on `s_mdia` with more than one thread (see the report);
  that deck is fork-only until this is understood.
