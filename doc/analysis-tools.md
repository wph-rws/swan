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
or IPC cannot be measured; `rr`, likwid and most of VTune need those counters
as well. The processor has performance and efficiency cores, so pin threads
for multicore timings.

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
