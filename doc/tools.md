# SWAN development tools

These are the tools used to build, test and measure the SWAN fork. The local
paths were checked on the Windows and WSL development machine on 4 December
2026. In this list `~/.venv` is `/home/wilbert/.venv`. On another Linux machine,
use `command -v TOOL` to find the executable on your `PATH`.

## Build tools and libraries

| Tool | Linux / WSL path | Native Windows path | Use in SWAN |
| --- | --- | --- | --- |
| GNU Fortran 16.2 | `/usr/bin/gfortran-16` | `C:\msys64\ucrt64\bin\gfortran.exe` | Reference compiler for serial, OpenMP, MPI, netCDF and CI. |
| LLVM Flang 22 | `/usr/bin/flang-22` | | Second compiler for checks. |
| Intel Fortran `ifx` 2026.2 | `/opt/intel/oneapi/compiler/latest/bin/ifx` | `C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin\ifx.exe` | Second compiler for checks. |
| GNU C | `/usr/bin/gcc-16` (versioned), `/usr/bin/gcc` (system default) | `C:\msys64\ucrt64\bin\gcc.exe` | Builds the C helper for prefetching and small measurement tools. |
| CMake and CTest | `~/.venv/bin/cmake` and `~/.venv/bin/ctest`, with system copies in `/usr/bin` | `C:\msys64\ucrt64\bin\cmake.exe` and `ctest.exe` | Configure the build and run the registered tests. CMake 3.20 or newer. |
| Ninja and GNU make | `~/.venv/bin/ninja`, `/usr/bin/ninja` and `/usr/bin/make` | `C:\msys64\ucrt64\bin\ninja.exe` | Run the build. The Windows benchmark helper uses Ninja. |
| Python 3 and pytest | `~/.venv/bin/python3`, `~/.venv/bin/pytest` | | Run project scripts and Python tests from WSL. NumPy and SciPy are in the same environment. |
| FFTW3 | `/usr/lib/x86_64-linux-gnu/libfftw3.so` | `C:\msys64\ucrt64\bin\libfftw3-3.dll` | Required for SWAN builds. |
| METIS | `/usr/lib/x86_64-linux-gnu/libmetis.so` | `C:\msys64\ucrt64\bin\libmetis.dll` | Optional unstructured MPI mesh partitioning (`-DMETIS=ON`). |
| Open MPI / MS-MPI | `/usr/bin/mpifort`, `/usr/bin/mpiexec` | `C:\msys64\ucrt64\bin\mpif90.exe` and `C:\Program Files\Microsoft MPI\Bin\mpiexec.exe` | Build and run MPI variants. |
| netCDF-Fortran | `/usr/bin/nf-config`, `/usr/include/netcdf.mod`, `/usr/lib/x86_64-linux-gnu/libnetcdff.so` | `C:\msys64\ucrt64\bin\nf-config`, `C:\msys64\ucrt64\include\netcdf.mod`, `C:\msys64\ucrt64\bin\libnetcdff-7.dll` | Optional netCDF output (`-DNETCDF=ON`). `nf-config --fflags` and `nf-config --flibs` show the compiler and linker flags. |
| Git and GitHub CLI | `/usr/bin/git`, `~/.local/bin/gh` | | Work with revisions, GitHub and CI runs. |
| PowerShell, Command Prompt and WSL path conversion | `/usr/bin/wslpath` | `C:\Windows\System32\WindowsPowerShell\v1.0\powershell.exe` and `C:\Windows\System32\cmd.exe` | Launch native builds, timings and VTune from WSL. Windows drive `C:` is mounted at `/mnt/c`. |

For Linux builds, select `-DCMAKE_Fortran_COMPILER=/usr/bin/gfortran-16`
explicitly. Set `OMPI_FC=gfortran-16` for Open MPI builds and
`FC=/usr/bin/gfortran-16` for the strict diagnostics script. See the
[compiler instructions](../AGENTS.md#compiler) for the local Open MPI settings
and the [support matrix](support-matrix.md) for the checked build variants.

The Intel oneAPI setup scripts are `/opt/intel/oneapi/setvars.sh` in WSL and
`C:\Program Files (x86)\Intel\oneAPI\setvars.bat` in Windows Command Prompt.

From WSL, `python3 benchmarks/windows/build_commit.py HEAD` builds a Windows
OpenMP executable and prints its path. The default executable path is
`C:\temp\swan-win\<short-commit>\build-omp\bin\swan.exe`. The `build-omp`
folder holds `build-info.txt`. The configuration and build logs are one level
up, next to the exported source folder. The helper also accepts a branch, tag
or commit, plus `--kind serial`, `--kind mpi` or `--worktree`. The worktree
mode exports files tracked by Git. [Windows build helper](../benchmarks/windows/build_commit.py)

## Profilers and timing tools

| Tool | Local path | What it measures or shows |
| --- | --- | --- |
| Intel VTune 2026.3 | `C:\Program Files (x86)\Intel\oneAPI\vtune\latest\bin64\vtune.exe` and `vtune-gui.exe` in the same folder | CPU time per routine, where threads wait and hardware counter samples for a native Windows build. `_NT_SYMBOL_PATH` is set machine-wide to `srv*C:\Symbols*https://msdl.microsoft.com/download/symbols` for Windows DLL symbols. |
| `perf` | `/usr/bin/perf` | Samples CPU time on WSL with `perf record -e cpu-clock:u`. This WSL setup exposes software events. |
| Valgrind / Callgrind | `/usr/bin/valgrind`, `/usr/bin/callgrind_annotate` | `valgrind --tool=callgrind` counts executed instructions. `callgrind_annotate` reads the `callgrind.out.*` file. |
| Valgrind / Memcheck | `/usr/bin/valgrind` | `valgrind --tool=memcheck` checks invalid memory accesses, uses of uninitialised values and leaks. |
| hyperfine | `/usr/bin/hyperfine` | Repeats a command and reports elapsed time and spread. |
| CPU affinity | `/usr/bin/taskset` in WSL and `start /affinity` in Windows `cmd.exe` | Selects logical CPUs. On this laptop, use the native Windows benchmark scripts to pin runs to performance cores. |
| GNU binutils and GDB | `/usr/bin/addr2line`, `/usr/bin/readelf`, `/usr/bin/objdump`, `/usr/bin/nm`, `/usr/bin/gdb` | Map profile addresses to source, inspect symbols and instructions, check build metadata and debug a run. |
| LLVM 22 (`llvm-mca`) | `/usr/bin/llvm-mca-22` (full toolchain in `/usr/lib/llvm-22/bin`) | Static pipeline and throughput model for assembly loops (`llvm-mca-22 -mcpu=meteorlake`); the package also provides `llvm-objdump-22`, `llvm-nm-22` and `llvm-readelf-22`. |
| Heap-allocation tracer | [`doc/measurements/malloc_sites.c`](measurements/malloc_sites.c) | `LD_PRELOAD` wrapper on WSL that counts heap allocations per call site, helping catch allocations that contend on the Windows heap lock. |

Run the VTune wrapper from the repository root in WSL. Set `DECKDIR` to a
case folder with an `INPUT` file or a single `.swn` file. Use `--input` to
select a command file when needed.

```bash
EXE=$(python3 benchmarks/windows/build_commit.py HEAD --variant g --flags=-g)
python3 benchmarks/windows/vtune_profile.py "$EXE" "$DECKDIR" --collect hotspots
```

The wrapper writes results under `C:\temp\swan-win\vtune-jobs`
(`/mnt/c/temp/swan-win/vtune-jobs` in WSL). Each job keeps the VTune result,
`summary.txt` and `functions.csv`. Hardware counter jobs also write
`events.csv` and use the scheduled task `\SWAN\VTune`. See
[VTune setup and collection modes](analysis-tools.md#vtune-under-windows).

The Windows [speed suite](../benchmarks/windows/speed_suite.ps1) times two
builds in turn and writes JSON summaries and CSV run records under `-OutDir`.
[Generate the decks](../benchmarks/speed_decks.py) and
[summarise the results](../benchmarks/speed_suite_report.py) from WSL. The
[benchmark notes](../benchmarks/speed-vs-upstream.md) record the commands,
commits, thread counts and CPU affinity used for past measurements.

## Source analysis and checks

| Tool | Location | Use |
| --- | --- | --- |
| FORD and Graphviz | `~/.venv/bin/ford`, `/usr/bin/dot` | `ford doc/ford.md` writes routine pages and call graphs to `build-ford/`. |
| Universal Ctags and ripgrep | `/usr/bin/ctags`, `rg` on `PATH` (`command -v rg` gives the active copy) | Find declarations, callers and uses of Fortran names. |
| gcovr and GNU gcov 16 | `~/.venv/bin/gcovr`, `/usr/bin/gcov-16` | Show which source lines a case ran in a coverage build. |
| Fortitude | `~/.venv/bin/fortitude` | `fortitude check src/` checks Fortran constructs using [`fortitude.toml`](../fortitude.toml). |
| Fortran layout | [`scripts/fortran_layout.py`](../scripts/fortran_layout.py) | Format changed Fortran with `python3 scripts/fortran_layout.py format FILE`. |
| Upstream source map | [`scripts/upstream_map.py`](../scripts/upstream_map.py) | Find an upstream name in the fork with `python3 scripts/upstream_map.py where NAME`. |
| Quick check | [`scripts/quick_check.py`](../scripts/quick_check.py) | Build, run the short tests and compare output across thread counts and against a base revision. Run `python3 scripts/quick_check.py --base main` on a branch. |
| Gate selection and strict diagnostics | [`scripts/select_gates.py`](../scripts/select_gates.py), [`scripts/strict_diagnostics.py`](../scripts/strict_diagnostics.py) | Pick the pre-merge checks and run the compiler warning check. See the [gate guide](gates.md). |
| Build matrix and upstream comparison | [`scripts/build_matrix.py`](../scripts/build_matrix.py), [`scripts/upstream_delta.py`](../scripts/upstream_delta.py) | Check build variants and compare results with the pinned TU Delft source. |
| Field validation | [`scripts/validate.py`](../scripts/validate.py) | Compare model results with observations. See the [validation guide](../validation/README.md). |

The [analysis notes](analysis-tools.md) give the full FORD, Ctags and coverage
commands and explain how to read the profiles.
