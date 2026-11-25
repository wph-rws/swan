# Speed notes

These notes were part of AGENTS.md until 25 November 2026, when that file was cut
down to the working rules. The text is as it was there, under new headings;
every measurement keeps the commit it was made on.
Where a later commit showed a conclusion wrong, a note that starts with
"Later" says so.

The rules for speed work are in [AGENTS.md](../AGENTS.md), "Speed work"; the
timings against upstream are in
[benchmarks/speed-vs-upstream.md](../benchmarks/speed-vs-upstream.md).

## Run time of the operational so-rp deck

Runs on the operational so-rp grid take about 2.5 s per iteration on four
pinned cores, about a minute and a half for a run of 37 iterations
(13 November 2026, commit `73fa363`: 91 s at the reference condition, against
207 s at `e68e9be`). On 15 November 2026, at `2466aa4`, the same run took 85 s,
against 236 s at `e68e9be` and 152 s (35 iterations) for the operational
binary RWS 41.31A.1, which is an Intel build (one run each on four threads,
under WSL2 on CPUs 0, 2, 4 and 6, because that binary is a Linux program).
On 21 November 2026, under Windows on four performance cores, it took 77 s
with the source of `eac0131` against 80 s at `51fa9a9` (medians of six
runs), and 193 s against 210 s on one thread. On six threads it was no
faster than on four that evening, for either program, with the laptop in
use (benchmarks/speed-vs-upstream.md).

## Measured facts

Measured facts about speed, each on the decks, threads and commit it names.
A negative result holds for that case; it is not a ban on the direction.

- **Subnormal numbers.** A result below 1.2E-38 is a subnormal number, and
  the processor computes with those many times slower. The DIA makes them
  all the time, because it multiplies three energy densities that are tiny
  in the directions against the wind. Since commit `55c3af3` the run
  computes with abrupt underflow (`IEEE_SET_UNDERFLOW_MODE` in `SWMAIN`, and
  per thread in `SWCOMP` and `SwanCompUnstruc`). A build with the Intel
  compiler has always done that by default, and treats subnormal input as
  zero as well; gfortran only does it when asked. So the Intel compiler
  makes upstream faster and the fork not: on Voordelta upstream runs 1.3
  to 1.4 times as fast with ifx 2026.2 as with gfortran, the fork 6% slower,
  and with ifx on both sides the fork is 2.0 times as fast as upstream on
  one core and 1.6 times on four threads, against 2.8 and 2.7 times with
  gfortran on both sides (15 November 2026, commit `f0ab262`, under WSL2,
  five runs in turn; benchmarks/speed-vs-upstream.md). It took a third off the run time of Voordelta and
  more off a deck with the so-rp physics (the commit message has the
  numbers). On the small decks only the test-point source-term spectra
  change, in values seventeen orders below the largest; the so-rp table
  shifts by up to 0.09 mm in Hs, because an iteration that has not settled
  carries a change in the last digit along. The call must stay in those
  routines themselves: the standard restores the mode when a procedure that
  changed it returns, on the thread that returns; every other thread puts
  its own mode back at the end of the parallel region. A simple loop
  that takes fifty or more clock cycles per element is the sign to look for
  them again; setting the mode from outside with a small preloaded library
  (`_mm_setcsr`) shows in one run whether they are the cause.
- **AVX2 and other build variants, as measured.** Measured on 13 November 2026 on the
  same earlier state of commit `73fa363`, under Windows on P-cores
  (gfortran 16.2, OpenMP, sphys and Voordelta, seven runs per build in
  turn): `-march=x86-64-v3
  -ffp-contract=off` is 2 to 4% faster on one core and `SWAN_NATIVE`
  (`-march=native -ffp-contract=off`) 1 to 2%; on four cores neither shows
  a difference above the noise of about 10%. Measured again on 15 November
  2026 at `2466aa4` (Voordelta and the so-rp physics on a small grid, one and
  four threads): every difference is within 3%, in either direction. Output
  is byte-identical in all three builds. So the portable Release build is
  the one to use and to hand out. Profile-guided optimisation gave 10% on
  Voordelta, 7% on a deck it was not trained on and nothing on the so-rp
  physics (serial, same day); it is not part of the build. On 23 November
  2026, at `d596a10` under Windows on six OpenMP threads, `x86-64-v3`,
  `SWAN_NATIVE` and either with FMA contraction were again no faster than
  the portable build on Voordelta or on the operational so-rp deck (the
  first two byte-identical, FMA within 1.7 mm of Hs). A profile-guided
  build trained on those two decks took 5% off so-rp, nothing off
  Voordelta, 4 to 7% off three related structured decks on one core, and
  made the unstructured Voordelta deck 4 to 6% slower; with
  `-funsafe-math-optimizations` or FMA on top it took 6 to 8% off so-rp,
  within 2.2 mm of Hs (benchmarks/speed-vs-upstream.md, "The fastest
  build" and "Checks").
- **Where the threads lose time.** On six performance cores Voordelta runs
  3.4 times as fast as on one, with OpenMP and with MPI alike (15 November
  2026, `2466aa4`, under Windows). Six serial runs side by side each take 18%
  longer than one alone, so that much is the hardware. With six threads the
  computing itself takes 39% more time than on one thread. A thread waits
  for the row before it a tenth of the time. The part that one thread does
  alone is 0.003 s. Another schedule was tried on the same day
  (`benchmarks/windows/band_schedule.patch` on `89d4af9`): each thread a
  band of neighbouring rows, so that a row is seldom read from another
  core. Output stayed byte-identical, but Voordelta became 8 to 9% slower
  on four and six threads and a fully wet grid no faster: the threads
  computed 6 to 8% less, and waited more, because the dry points lie
  differently in every band. So the row pipeline stays, and the reads from
  other cores are only a small part of the loss.
  benchmarks/speed-vs-upstream.md has the numbers and the build with the
  timers (`benchmarks/windows/p1_probe.patch`).
  Later, on 22 November 2026 (`beeafae`), tiles of 4 by 4 to 8 by 8 points,
  taken by the threads from a queue of ready tiles, did beat the row
  pipeline: on four threads of the operational so-rp deck the waiting went
  from about 16% of the processor time to under 1%, and together with the
  rest of that commit the deck ran twice as fast on four and six threads.
  The band schedule failed; the direction did not.
- **`QUADRUPLET 3` is no shortcut.** Computing the DIA once per iteration
  instead of at every sweep saves no time (Voordelta 12.2 s against 11.9 s,
  so-rp physics 1.80 s against 1.74 s; same day and commit) and changes the
  answer: on Voordelta by up to 11 cm in Hsig at the deck's own stop and by
  up to 22 cm after 200 iterations, on the operational so-rp deck by up to
  5 mm.
- **An instruction count is not a time.** On Voordelta at `51fa9a9`,
  clearing memory was 16% of the instructions that callgrind counts and 5%
  of the time in a `perf` profile; the limiter `PHILIM` was 3% of the
  instructions and 7% of the time (21 November 2026). A clear is a few fast
  instructions per cache line; the limiter was a test per bin that mostly
  says no. An instruction count compares two forms of the same loop well.
  To find where the time goes, or whether a change is worth its code,
  profile under WSL (`perf record -e cpu-clock:u`) and then time under
  Windows. The commit of 21 November (`eac0131`)
  takes 5% off Voordelta, a quarter off a run on an unstructured grid and a
  quarter off a run with ST6 (benchmarks/speed-vs-upstream.md). With the
  work of 22 November as well, the fork runs Voordelta 5.3 times as fast
  as upstream on one core with both built at `-O3`, 5.0 to 5.5 times with
  MPI on one to six processes and 5.2 to 5.6 times with OpenMP (5.6 to 6.0
  if upstream ran as much slower as its anchor run that day), and 6.9 to
  8.0 times as fast as upstream as it builds itself; on six threads it
  runs the operational so-rp deck 8.2 times as fast as upstream at `-O3`
  (23 November 2026, the default Release build of `d596a10` against the
  upstream times of 21 November, checked with three anchor runs, under
  Windows on the performance cores).
