# Analysis tools

These notes were part of AGENTS.md until 25 November 2026, when that file was cut
down to the working rules. The text is as it was there, under new headings;
every measurement keeps the commit it was made on.


These tools are installed locally (FORD, gcovr and fortitude in `~/.venv`, the
rest through apt). Use them before reading large parts of the source by hand.
Their output goes to `build-*` directories, which git ignores.

- **Who calls what: FORD.** `ford doc/ford.md` (about 30 s) writes a page per
  routine to `build-ford/`, with its arguments, the modules it uses, and
  graphs of what it calls and what calls it, for example
  `build-ford/proc/swcomp.html`. Several modules in `src/` exist in two
  versions of which only one is built; the project file follows the MPI build
  with netCDF and says which versions it takes. Look up the callers before
  changing the arguments or the side effects of a routine.
- **Where something is defined: ctags.**
  `ctags -R --languages=Fortran --fields=+nKS --extras=+q -f build-ford/tags src/`
  takes less than a second. `grep -P '^SWCOMP\t' build-ford/tags` then gives
  the file, line, module and argument list. Plain `rg` also finds every use.
- **Which code a deck runs: gcovr.** Build with coverage in a separate
  directory (`-DCMAKE_Fortran_FLAGS="--coverage -O0"
  -DCMAKE_EXE_LINKER_FLAGS=--coverage`, here `build-coverage/`), run the
  deck, then `gcovr --root . --filter src/ --gcov-executable gcov-16
  --object-directory build-coverage`. Use it to check that a test really
  reaches the code it claims to test.
- **Error-prone constructs: fortitude.** `fortitude check src/` uses
  `fortitude.toml`, which selects only rules that can point at a real error
  (about 140 findings, mostly known and harmless). The style rules are left
  out on purpose: the layout is set by `scripts/fortran_layout.py`, which
  keeps the upstream text recognisable line by line.
- **A second compiler: LLVM flang 22.** It is a check, not a supported route
  (see [doc/support-matrix.md](support-matrix.md)); references and gates
  stay on gfortran. Build with
  `-DCMAKE_Fortran_COMPILER=/usr/bin/flang-22` in `build-flang/`. On
  10 November 2026 (commit `aea2500`, flang 22.1.8) the whole source compiled
  without a Fortran warning, and `-fsyntax-only -pedantic` found only two
  unused variables (`IJ` and `IK`, which only an OpenMP clause uses) and six
  TARGET arguments, none of which keeps a pointer after the call. Of the 67
  CTest tests, 64 pass (15 November 2026, commit `365afb3`). `setup` and
  `source_terms_st6` differ only in rounding (34 of 1722 set-up values by one
  in the last printed digit; Hsig of ST6 within 0.7 mm of the reference), and
  in `input_validation` the case `BF-49-directory-as-file` fails because the
  flang runtime opens a directory without an error and fails at the first
  read, where gfortran refuses to open it.
- **Why compilers give other last digits.** Three causes, all found on
  15 November 2026, none a fault in the code. (1) The mathematical library:
  glibc, Intel's library and the Windows run-time library round `exp`,
  `sinh`, `pow` and others differently in the last bit. (2) glibc's vector
  versions of those functions, which gfortran calls in vectorised loops from
  `-O2` on and which round differently from the scalar ones: that is why
  ST6, Madsen friction, ripples and the exact quadruplets differ between
  `-O1` and `-O2`; `-O0` and `-O1` agree on every example deck. (3) Integer
  powers: a compiler may multiply in any order, so powers of four and above
  are written out (`src/swan_integer_powers.f90`, and `(X*X)**2` for a
  fourth power). With that, flang gives byte for byte the output of a
  gfortran build without the vector library (`-nostdinc
  -fintrinsic-modules-path ...`, or `-fno-tree-vectorize`) on 50 small
  decks. Leaving the vector library out costs gfortran 0 to 2%; switching
  all vectorisation off costs 15 to 34% (WSL2, `2466aa4`). Intel ifx needs
  `-fp-model precise`, which CMake passes: its default model reorders
  products differently in the serial and the OpenMP build. An iteration
  that does not settle (Voordelta, ST6) lets one different bit grow to a
  millimetre in Hsig, so a difference of that size between compilers or
  between Linux and Windows does not point to an error.
- **Timing: hyperfine.** `hyperfine -w 1 -r 5 -N --prepare 'cp deck.swn INPUT'
  swan.exe` gives a mean and spread over repeated runs. The rules under
  "Performance measurements" still apply. Callgrind (`valgrind --tool=callgrind`)
  counts instructions and is reproducible, which a wall-clock time is not.

What does not work here: WSL2 gives no hardware performance counters, so
`perf` only has software events (`task-clock`, `cpu-clock`) and cache misses
or IPC cannot be measured; `rr` and likwid need those counters as well. VTune
does run, under Windows itself; see "VTune under Windows" below. The
processor has performance and efficiency cores, so pin threads for multicore
timings.

WSL2 also hides which logical CPU is which kind of core, and a virtual CPU
is not tied to a physical one: `taskset` in WSL picks a CPU number, not a
kind of core. Two builds run in turn on the same CPU numbers can still be
compared. An absolute time or a scaling figure needs a run under Windows
itself, where the kinds are known (`GetSystemCpuSetInformation`): on this
machine (Core Ultra 9 185H) the P-cores are the logical CPUs 0-1 and 10-19,
two per core, the E-cores are 2-9, and 20-21 are the two low-power E-cores.
`start /affinity` pins a run there, and the MSYS2 ucrt64 gfortran 16.2 builds
the fork with CMake and Ninja; `powershell.exe` and `cmd.exe` can be called
from WSL. Measured that way on 13 November 2026 on an earlier state of
commit `73fa363`, without its changes to the Thomas solver and `SPROXY` (sphys
and Voordelta, one thread): an E-core takes 1.45 to 1.5 times as long as a
P-core; on 15 November 2026 at `2466aa4`, with the laptop in use, 1.3 times
(Voordelta). The sweep is a pipeline of grid rows with `SCHEDULE(STATIC,1)`, in
which every row waits for the row before it, so the slowest thread sets the
pace: one E-core among the threads slows all of them.

## VTune under Windows

Intel VTune 2026.3 is installed under Windows and profiles the Windows build
of the fork. It answers two questions that perf under WSL cannot: how much of
the processor time is spent waiting, and on what. It reads the debug
information that gfortran writes, so no conversion to Windows symbols is
needed. Tried on 3 December 2026 on commit `10acd3a` (MSYS2 gfortran 16.2,
OpenMP, built with `-g`), with the deck `s_current` of the speed suite on four
threads, a run of 2.4 s:

- **Where the time goes: `-collect hotspots`.** Processor time per routine,
  with the names that LTO leaves: `swcomp._omp_fn.0.lto_priv.0` is the
  parallel region of `SWCOMP`, `strsd_cached.constprop.0` a copy of
  `STRSD_CACHED` for constant arguments. Some code that LTO split off has no
  name and shows as `func@0x14000348b`. `addr2line -e swan.exe 0x14000348b`
  under WSL, on the same binary, gives its file and line; here both such
  entries were lines of `SWSIP_SAME_RANGE`.
- **Where threads wait: `-collect threading`.** Waiting time per
  synchronisation object, and how often a thread waited there. The barriers
  of libgomp show as semaphores: in a small test program with 400 parallel
  regions on four threads, one semaphore had 1,200 waits, three per region.
  VTune also splits processor time into effective time and spin time. In a
  perf profile a spinning thread just counts as busy.
- **Instructions per routine: hardware counters.** The analyses on
  hardware events (`-collect uarch-exploration`, `memory-access`) need
  administrator rights, and they work although Windows runs with
  virtualisation-based security for WSL2. On the same deck,
  `uarch-exploration` gave the instructions retired per routine (25.2
  billion in `SWSNL2`, 7.8 billion in the parallel region of `SWCOMP`) and
  the share of the pipeline that waits on memory. That is the job callgrind
  does under WSL, now on the Windows program. Two limits. The counts are
  estimates: VTune samples every few million events and multiplies, where
  callgrind counts every instruction; for runs of seconds the error is
  small. And the driver for call stacks (`vtss`) does not start on this
  machine, probably because Windows memory integrity blocks it, so hardware
  samples come per routine without the chain of callers.

The steps, all from WSL:

1. Build with debug information. `-g` adds the names and lines; in the build
   of `10acd3a` it changed 71 instructions, and only in which register they
   use:

       EXE=$(python3 benchmarks/windows/build_commit.py HEAD --variant g --flags=-g)

2. Run VTune on a deck folder (the command file is its `INPUT`, the file
   given with `--input`, or its only `.swn`):

       python3 benchmarks/windows/vtune_profile.py "$EXE" DECKDIR
       python3 benchmarks/windows/vtune_profile.py "$EXE" DECKDIR --collect threading
       python3 benchmarks/windows/vtune_profile.py "$EXE" DECKDIR --collect uarch-exploration

   The script copies the deck to a job folder under
   `C:\temp\swan-win\vtune-jobs`, pins the threads to performance cores
   (`--threads`, default 4), and prints the summary. The job folder keeps
   the result for the VTune window, `summary.txt`, the time per routine in
   `functions.csv` and, for hardware counters, the counts per routine in
   `events.csv`.

3. The analyses on hardware counters go through the scheduled task
   `\SWAN\VTune`, which runs them with administrator rights without asking.
   Set it up once with `vtune_profile.py --install`; Windows asks for
   permission that one time. The task runs `vtune_job.ps1` from
   `C:\ProgramData\swan-vtune`, which only administrators can change, and
   that script accepts only a `swan.exe` under `C:\temp\swan-win`, a few
   VTune analyses and up to six threads. What the task opens up: any program
   of the user can start it, and the `swan.exe` it runs lies in a folder the
   user can write to. How to remove it is in `vtune_task_install.ps1`.

What a recording is not:

- **It is not a timing.** Recording costs time, and `uarch-exploration`
  switches between groups of counters during the run, so each count is
  extrapolated from part of it. Times come from
  `benchmarks/windows/speed_suite.ps1`.
- **A short run gives few samples.** VTune takes about one sample every
  10 ms per thread, so a deck of a few seconds is the shortest that gives a
  usable picture.
- **Windows routines and symbols.** By default VTune warns "Cannot locate
  debugging information" for `ntdll.dll`, `ucrtbase.dll` and other Windows
  DLLs, and lists their time under the DLL. Setting `_NT_SYMBOL_PATH` to
  `srv*C:\Symbols*https://msdl.microsoft.com/download/symbols` at Machine
  scope (now configured on this machine) lets both `vtune-gui.exe` and the
  scheduled task `\SWAN\VTune` download and cache Microsoft's `.pdb` files so
  Windows heap and lock functions appear by name.
