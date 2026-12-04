# AGENTS.md

Shared project instructions for AI coding agents (Codex, Claude Code and others) in this SWAN repository.

## Language

Write clear, plain English in documentation, code comments and commit messages,
as upstream TU Delft does. Use short sentences and ordinary words. Explain a
finding first in plain terms (what is going on, how you know, what it means)
and only then in terms of the code. Avoid stacked jargon, a marketing tone, and
lists of routine names or counts without explanation. Commit messages are full
prose: what changed, why, and how it was checked. Proper names stay as they
are: SWAN commands, routine names, file names, `ASLR`, `git bisect`. Replies to
the user stay in Dutch.

## Progress updates

For work with several steps, send short updates directly in the chat while
you work. Start by saying what you will check. Then share findings that
affect the next step, explain important choices, and report blockers as they
come up. Before a long build, test or model run, say what it will check and
give an estimate if you have one. If it takes longer, report what is still
running and what you know so far.

## Repository layout

- `origin` = `wph-rws/swan` (GitHub), `upstream` = TU Delft (`gitlab.tudelft.nl/citg/wavemodels/swan`).
- Current version: SWAN **41.51** (see `SWAN_VERSION_NUMBER` in `src/swanmain.f90`). The upstream remote in this repository only goes back to **41.41**; 41.31 is not in it.
- The source has been modernised from fixed-form (`.ftn`/`.f`) to free-form Fortran (`.f90`).
- Available locally only: `so-rp_swan/` with the operational so-rp/Voordelta case (grid, bottom, the reference binary **RWS 41.31A.1**). In git are the operational deck, the corrected template and the condition matrix in `so-rp_swan/matrix/`.

## Upstream code in the fork

A procedure with an upstream name stays, where it can, in the fork file with
the name of its upstream file (`SWCOMP` from `swancom1.ftn` in
`swancom1.f90`). Move upstream code to another file only to break a module
cycle or for a clear reason of content, such as the wave-induced set-up in
`swan_wave_setup.f90`; do not split a file for its size alone.
[doc/upstream-map.json](doc/upstream-map.json) records every upstream
procedure and shared variable that is not where its name says, with the
reason, and `scripts/upstream_map.py check` (pytest gate) fails on a move
without an entry. `scripts/upstream_map.py where NAME` finds upstream code in
the fork; for a new upstream release follow
[doc/upstream-import.md](doc/upstream-import.md).

Every Fortran source has one layout, set by `scripts/fortran_layout.py`:
three spaces per level, `&` at the end of a continued line, no code line
longer than 132 characters, TU Delft headers after the procedure statement
with the declarations in sections 4 to 6. The script also converted the
upstream fixed-form files, and it refuses to write a file whose statements
would change. Run `python3 scripts/fortran_layout.py format <file>` after an
edit; `tests/test_fortran_layout.py` (pytest gate) fails on a file that is
not in the layout. Because the conversion and the layout came in their own
commits, a line can be traced to upstream: `git blame -w -C -C
--ignore-revs-file .git-blame-ignore-revs <file>` skips them (set
`git config blame.ignoreRevsFile .git-blame-ignore-revs` once to make it the
default). How the history is built, and how to find the commit of a fix, is
in [doc/history.md](doc/history.md).

## Traceability

- Every bug fix has one commit, which holds the fix, its test and its row in
  the bug-fix table, and ends with the trailer `Bug-fix: BF-NN`
  (`git log --grep='Bug-fix: BF-62'` finds it). The table names the commit.
  A later correction of a fix that is already pushed gets its own commit with
  the same trailer. Nineteen fixes have their test elsewhere or none;
  [doc/history.md](doc/history.md) lists them and says why.
- A measurement in this file, in the bug-fix table or in a commit message
  names the commit or tag it was made on, not only the date; a number
  without one cannot be repeated after the code moves on. The history was
  rebuilt on 10 November 2026. The measurements made before that day were
  repeated on the rebuilt history on 10 and 11 November 2026, at commits
  `aea2500` and `20bfacb`, whose sources differ only in comments;
  doc/history.md lists the few that were not. Test builds, small programs
  and scripts that a repeated number needs are in `doc/measurements/`.

## Speed work

Speed is half of what this fork is for; the other half is fixing what is
wrong in upstream SWAN. Users wait for long runs, often nonstationary and on
several cores, so a faster SWAN is worth real work and some boldness.

**The decision rule.** A change that makes runs faster goes in, on by
default and without a switch, when:

1. it is faster on the decks it was timed on, or at least not slower, on one
   thread and on several;
2. its output stays within rounding size: `scripts/quick_check.py` finds
   every quantity within its tolerance (1 mm in wave height, depth and water
   level, 0.01 s in periods, 0.1° in directions and spreading, 1e-3 of the
   largest value for every other quantity, spectra and source terms) and the
   same number of iterations;
3. its output is the same at every thread count.

A change that moves the results further goes in, on by default, when the
difference stays within the convergence error of the deck
([doc/convergence.md](doc/convergence.md)); otherwise it becomes an option,
and the reason is written down with it.

**Leaving a change out needs a measured reason:** it is slower, it makes no
difference at all, or it gives a wrong answer. "Only 2%", "within the noise"
and "not byte-identical" are not reasons. Small gains stack: ten gains of 3%
take a quarter off a run. Byte-identical output is not a goal; output already
differs between compilers, optimisation levels, and Linux and Windows. Report
the size of a difference (mm of Hs), not that there is one. Byte equality
stays useful as a cheap check for a change that should not touch the
arithmetic, and `scripts/quick_check.py` reports it for every file.

**A negative result holds for the case it was measured on.** Write down the
deck, the thread count and the commit, and do not read it as a ban on the
direction. On 15 November 2026 a band schedule for the threads failed on
Voordelta, and the conclusion was that the row pipeline should stay; a week
later tiles taken from a queue (`beeafae`) cut the waiting on the so-rp deck
from 16% of the processor time to under 1%.

**How to work.**

- Start in the code. Read what each routine does at every visit of a grid
  point: what nothing reads, what is computed again, what asks the heap for
  memory, what does not vectorise, where threads wait for each other. The
  gains of November 2026 came from there, not from compiler flags or a
  smarter iteration.
- Find where the time goes with a profile (`perf record -e cpu-clock:u`
  under WSL). A thread that spins on a lock counts as busy in such a profile,
  and under Windows all threads share one heap lock; look at waiting and at
  heap requests separately (`doc/measurements/malloc_sites.c`, and the busy
  counts of `benchmarks/windows/speed_vs_upstream.ps1`).
- Look at nonstationary runs as well as stationary ones. They take other
  routes: the SWSIP solve and the depth-dependent tables at every time step.
  A time step often uses all its iterations (on the Puerto Rico deck the
  stop is never reached), so there the cost of one iteration counts, not a
  better stop.
- After each step, run `scripts/quick_check.py` (about a minute) and nothing
  more: no rounds of decks, no full gates, no timing per step. Spend the time
  on the code.
- Work in bundles, and time a bundle once against its base when it is done.
  A gain of 3% is lost in the noise of one step, not in that of ten.
- Building and reviewing are separate steps. While building, follow the rule
  above. The review at the end of a bundle looks for wrong answers, races
  and MPI faults, not for reasons to drop a gain.

**How to time.** A time is only worth something when it can be repeated.

- Time on one thread and on several, and report both, with the thread
  count, the pinning and the cores. SWAN almost always runs on several
  cores, and a change that wins on one can lose on several.
- Time under Windows, on the performance cores, with 1, 2, 4 and 6 workers,
  each on a core of its own; never with 8. This machine (Core Ultra 9 185H)
  has six performance cores: logical CPUs 0-1 and 10-19, two per core; WSL
  does not show which CPU is which kind (`start /affinity` pins a run under
  Windows). Checks of the output itself can run under WSL. Build the
  programs for it from WSL with `python3 benchmarks/windows/build_commit.py
  COMMIT` (or `--worktree`), which copies the source of the commit to
  `C:\temp\swan-win`, builds it there with MSYS2 gfortran 16.2 and prints
  the path of its `swan.exe`; do not write a build script per round.
- Run the builds in turn, several times, and use the median. Time only on a
  quiet machine: check that no other agent, build or run is busy, and say so
  when that was not possible.
- An option that is off must cost nothing, on several cores as well.
- Output must not depend on the thread count. For a change to shared state,
  threads or reductions, check it more than once and with more threads than
  cores: a race may show in only a few runs (BF-70 showed in 11 of 100 runs
  at two threads).
- A run of the operational so-rp deck takes about a minute and a half on
  four threads. Use it for questions about that deck, not as a check of a
  code change; say the run time before starting one, and give each process
  its own cores (`taskset`; `OMP_PROC_BIND` alone puts the threads of every
  process on the same first cores).

What was measured so far, and what did and did not help, is in
[doc/speed-notes.md](doc/speed-notes.md) and
[benchmarks/speed-vs-upstream.md](benchmarks/speed-vs-upstream.md).

## Verification

- **While working: `python3 scripts/quick_check.py`** (about a minute; add
  `--base main` on a branch). It builds the working tree incrementally (an
  OpenMP build), runs CTest without its two slowest tests, and runs eight
  small decks (stationary and nonstationary, regular, spherical and
  unstructured grids, a current, the so-rp physics, ST6 and Voordelta) at 1
  and 4 threads and with a build of the base commit. For every output file
  it says whether it is byte-identical (SHA-256) and, if not, how large the
  difference is per quantity against its tolerance. Exit code 0 means
  identical or within tolerance, 1 a hard failure (build, CTest, crash,
  NaN, or output that depends on the thread count), 2 a difference beyond
  tolerance, which asks for a judgement by the rule above. For that
  judgement, `--noise` also runs an FMA build of the base, which only rounds
  differently, and says per deck whether the difference is within that
  rounding noise (by its rms).
- **For a change in behaviour,** add one small test aimed at it, which fails
  before and passes after. The set-up error of November 2026 passed every
  existing gate, because no deck used `SETUP`; one small deck found it.
- **Docs or comments only:** read the diff.
- **Once per change set, before it is merged:** the gates that
  `python3 scripts/select_gates.py --base <commit the branch started from>`
  picks, with the commands it prints (in CI, or locally).
  [doc/gates.md](doc/gates.md) says what each gate checks. A skipped gate
  stays at its last green commit; mention that commit with the change.
- **Against field measurements:** the validation suite
  (`scripts/validate.py`, [validation/README.md](validation/README.md)), on
  purpose for a change meant to change the physics or the numerics, and
  before a release. It is not a gate.

## Compiler

The compiler is **gfortran 16.2**, for everything: serial, OpenMP, MPI,
netCDF, the strict gate, the upstream build of the delta gate and CI. The
stored references and the strict-gate verdicts were made with it. Always choose
it explicitly: `-DCMAKE_Fortran_COMPILER=/usr/bin/gfortran-16` for CMake,
`FC=/usr/bin/gfortran-16` for `scripts/strict_diagnostics.py`, and
`OMPI_FC=gfortran-16` for MPI builds. The plain `gfortran` command may point to
another version, and another compiler version can shift output and warnings.
A build directory that continues incrementally after a compiler change mixes
versions; when in doubt, check `readelf -p .comment` on the binary. The
`mpi.mod` and `netcdf.mod` of the system packages can be read by gfortran 16.2.
Locally, OpenMPI needs
`OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm OMPI_MCA_mtl=^ofi OMPI_MCA_osc=^ucx` to
avoid crashing at start-up.

## Facts to know before running or comparing decks

- **Defaults changed in release 41.45.** A deck that does not choose its
  source terms itself gets other physics in 41.51 than in RWS 41.31: Van der
  Westhuysen instead of Komen without a `GEN` command, the wind drag of Wu
  even with `GEN3 KOMEN`, and other triads. To come close to 41.31, choose
  `GEN3 KOMEN DRAG FIT` and set `URCRIT=0.2 URSLIM=0.01` on the `TRIAD` line
  (after a bare `TRIAD` also `ITRIAD=11`; with `ITRIAD=1` also `DINT=-1` and
  `IC=2`). The third harmonic and the group-velocity weighting of the
  `ITRIAD=1` LTA cannot be switched off from a deck; on the so-rp deck about
  3 cm remains. Details and measurements:
  [doc/so-rp-and-41.31.md](doc/so-rp-and-41.31.md).
- **The so-rp deck.** Compare versions with the corrected template
  `so-rp_swan/par/so-rp_osk_org.swn`. The production deck asks for one grid
  row and column more than the grid file has and puts its boundary 40-140 m
  inside the wet sea boundary; the fork runs it only with `MAXERR = 3`
  (BF-67), and it needs the RWS/DZL `swaninit`, which sets `#` as the
  comment character.
- **Average over the wet points.** Dry points have Hsig = −9 (the exception
  value `EXCV`); an average that includes them is too low. Compare versions
  on the points that are wet in both, and say how many there are: on the
  corrected so-rp deck the fork finds five output points that upstream and
  RWS 41.31 miss (BF-56), 135 against 130.
- **Stopped is not converged.** SWAN's stopping criteria measure how much
  the result still changes, and under-relaxation (`ALFA`), which most decks
  here set, makes that change small. The operational so-rp deck stops too
  early: at low water and at 40 m/s mean Hs is 2 to 5 cm low, and at the
  reference condition single points are off by up to 16 cm. The
  balance residual and `NUMERIC ... EXTRAP` are the fork's tools for this:
  [doc/convergence.md](doc/convergence.md).

## Analysis tools

[doc/tools.md](doc/tools.md) lists the tools used to build, test and profile
SWAN, with their local paths under WSL and Windows and commands to get started.

Use these before reading large parts of the source by hand; their output
goes to `build-*` directories, which git ignores.
[doc/analysis-tools.md](doc/analysis-tools.md) has the commands and what each
one found.

- FORD (`ford doc/ford.md`): who calls what, per routine.
- ctags: where something is defined.
- gcovr: which code a deck runs, from a coverage build.
- fortitude (`fortitude check src/`): constructs that can point at a real
  error.
- LLVM flang 22: a second compiler, as a check, not a supported route. Why
  compilers give other last digits is explained there as well.
- perf under WSL (software events only), callgrind and hyperfine: profiles,
  instruction counts and repeated timings. An instruction count is not a
  time.
- VTune under Windows: processor time per routine of the Windows build, and
  how long and how often threads wait; with administrator rights also
  instruction counts from the hardware counters.
