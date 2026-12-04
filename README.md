# Welcome to the SWAN git repository — `wph-rws/swan` fork

> **About this fork.** This is the Rijkswaterstaat development line
> [`github.com/wph-rws/swan`](https://github.com/wph-rws/swan), based on
> SWAN 41.51. The reference is TU Delft
> [`gitlab.tudelft.nl/citg/wavemodels/swan`](https://gitlab.tudelft.nl/citg/wavemodels/swan)
> (upstream, stable 41.51). The features described below (CMake build options,
> choice of back ends, Fortran 2018 modules, CTest regression tests, a strict
> build in which every warning that can hide a defect has a verdict) describe
> **this fork**, not the unchanged
> upstream code. See [`doc/closing-account.md`](doc/closing-account.md) and
> [`doc/support-matrix.md`](doc/support-matrix.md) for the current state and
> the supported combinations. The individual fixes on top of the
> current TU Delft source are listed in
> [`doc/bug-fixes-vs-tu-delft-41.51.md`](doc/bug-fixes-vs-tu-delft-41.51.md).

[![release](https://img.shields.io/badge/release%20-%20v41.51%20-%20brightgreen?color=success)]()
[![site](https://img.shields.io/badge/sourceforge%20-%20site%20-%20blue?logo=sourceforge&color=informational)](https://swanmodel.sourceforge.io)
[![image](https://img.shields.io/badge/delftwaves%2Fswan%20-%20image%20-%20blue?logo=docker&color=informational)](https://hub.docker.com/r/delftwaves/swan)
[![docs](https://img.shields.io/badge/docs%20-%20GitHub%20pages%20-%20blue?logo=github&color=informational)](https://delftwaves.github.io/swan-docs/)
[![doi](https://img.shields.io/badge/DOI%20-%2010.1029%2F98JC02622%20-%20blue?color=informational)](https://doi.org/10.1029/98JC02622)
[![license](https://img.shields.io/badge/license%20-%20GPL_v3%20-%20orange?color=important)](/LICENSE)

### table of contents

- [introduction](#introduction)
- [installation](#installation)
  - [prerequisites](#prerequisites)
  - [instructions](#instructions)
  - [configuring the build](#configuring-the-build)
  - [clean up the build files](#clean-up-the-build-files)
- [getting started](#getting-started)
  - [run modes](#run-modes)
  - [how to run](#how-to-run)
  - [has a stationary run converged?](#has-a-stationary-run-converged)
  - [quick smoke test](#quick-smoke-test)
- [documentation](#documentation)
- [bugs and questions](#bugs-and-questions)

## introduction

SWAN is a third-generation wave model that computes random, short-crested wind-generated waves in coastal regions and inland waters.
For more in-depth background and scientific documentation, the reader is referred to the [SWAN website](https://swanmodel.sourceforge.io).
Please also check the [release notes](https://swanmodel.sourceforge.io/modifications/modifications.htm) for any additional information on the current version **41.51**.

This Readme provides a brief overview of software installation and configuration instructions for users and developers.
Please see the [Implementation Manual](https://swanmodel.sourceforge.io/online_doc/swanimp/swanimp.html) for additional documentation.

In addition to the installation, a brief outline on how to run the model is given below.

The SWAN software can be used freely under the terms of the [GNU General Public License](https://gitlab.tudelft.nl/citg/wavemodels/swan/-/blob/main/LICENSE).
It is permitted to copy, reuse, adapt and distribute the SWAN source code provided that proper reference is made to the original work.

## installation

#### prerequisites

To install SWAN on your local system, CMake and Ninja (or GNU make) need to be installed first.
We recommend to use [CMake 3.20+](https://cmake.org/) for building SWAN (check the version by typing `cmake --version`).
CMake is a build system and makes use of scripts (or configuration files) that control the build process.
There are installers available for Windows, Linux and macOS. See the
[download](https://cmake.org/download/) page for CMake installation instructions.

[Ninja](https://ninja-build.org/) is one of the many build tools to create executable files and libraries from source code.
The way it works is very similar to GNU make (or NMAKE for Windows); for example, it does not rebuild things that are already up to date.
Ninja can be downloaded from its [git repository](https://github.com/ninja-build/ninja/releases).

In addition to the build tools, Python 3 and the double-precision FFTW3
development library must be available on your local computer. On Ubuntu and
Debian, FFTW can be installed with:

```bash
sudo apt install libfftw3-dev
```

Check it by typing `python3 --version` on Linux or macOS, or `python --version`
on Windows. CMake uses Python for compatibility and regression checks; build
capabilities themselves are selected directly by CMake.

Finally, SWAN also requires a Fortran compiler with Fortran 2018 support to be present in your environment.
Popular Fortran compilers are [gfortran](https://gcc.gnu.org/fortran/) and
[Intel<sup>&reg;</sup> Fortran Compiler Classic](https://www.intel.com/content/www/us/en/developer/articles/tool/oneapi-standalone-components.html#fortran)
(as part of the Intel<sup>&reg;</sup> oneAPI HPC Toolkit) and both support the OpenMP standard.
Please check this [page](https://fortran-lang.org/learn/os_setup/install_gfortran) for the installation of gfortran on your platform.

Because the source code uses standard Fortran 2018, SWAN can be ported to
various architectures (e.g., Windows, Linux, macOS and Unix-like systems).
Qualified in this fork is GNU Fortran: the reference compiler is gfortran
16.2, for every build including MPI and netCDF (the stored test references
and the verdicts of the strict build were made with it). The build also recognises Intel `ifx`/`ifort`, Flang, IBM XL
and Fujitsu, but those routes are not qualified; Lahey and PGI/NVFortran are
outside scope. See [doc/support-matrix.md](doc/support-matrix.md).

#### instructions

##### 1. clone the repo and navigate to the top level source directory

```bash
git clone https://github.com/wph-rws/swan.git && cd swan
```

To compare with upstream (read only):

```bash
git remote add upstream https://gitlab.tudelft.nl/citg/wavemodels/swan.git
```

##### 2. create the build directory

At the top of SWAN source directory execute the following commands

```bash
mkdir build && cd build
```

This step is required to perform an out-of-source build with CMake, that is, build files will not be created in the `/swan/src` directory.

##### 3. build the software

Two CMake configuration files are provided as required for the build. They are placed in the following source directories: `./swan/CMakeLists.txt` and `./swan/src/CMakeLists.txt`.

The following two CMake commands should suffice to build SWAN

```bash
cmake .. -G Ninja
cmake --build .
```

The first command refers to the source directory where the main configuration file is invoked. The second command carries out the building in the build directory.

The package is actually built by invoking Ninja. An alternative would be to use GNU make, as follows

```bash
cmake .. -G "Unix Makefiles"
make
```

or just (in case your OS is Unix-like)

```bash
cmake ..
make
```

However, we recommend Ninja because it is faster than GNU make.

##### 4. install the package

To install SWAN, run either

```bash
cmake --install .
```

or with the GNU make

```bash
make install
```

The default install directory is `$HOME/wavemodels/swan` (Unix-like operating systems, including macOS) or `%LocalAppData%\Programs\wavemodels\swan` (Windows).
(These directories allow app installation without requiring administrator rights.) Instead, you may install SWAN in any other user-defined directory, as follows

```bash
cmake --install . --prefix /somewhere/else/other/than/default/directory
```

or

```bash
cmake .. -DCMAKE_INSTALL_PREFIX=/somewhere/else/other/than/default/directory
make install
```

After installation a number of subdirectories are created.
The executables end up in the `/bin` directory, the archive/library files in `/lib`, and the module files in `/mod`.
Additionally, the `/doc` folder contains the pdf documents, the folder `/tools` consists of some useful scripts and the `/misc` directory
contains all of the files that do not fit in other folders (e.g., a machinefile and an edit file).

Please note that the installation can be skipped (though not recommended). Executables and libraries are then located in subdirectories of the build directory.

#### configuring the build

The build can be (re)configured by passing one or more options to the CMake command with prefix `-D`. A typical command line looks like

```bash
cmake .. -D<option>=<value>
```

where `<value>` is a string or a boolean, depending on the specified option. The table below provides an overview of the non-required options that can be used.

|  option                  | value type |               description                 | default value           |
|:------------------------:|:-----------|:------------------------------------------|:-----------------------:|
| `CMAKE_INSTALL_PREFIX`   | string     | user-defined installation path            | `$HOME/wavemodels/swan` |
| `CMAKE_PREFIX_PATH`      | string     | semicolon-separated list of library paths | empty                   |
| `CMAKE_Fortran_COMPILER` | string     | full path to the Fortran compiler         | determined by CMake     |
| `CMAKE_BUILD_TYPE`       | string     | build configuration                       | `Release`               |
| `MPI`                    | boolean    | enable build with MPI                     | `OFF`                   |
| `COH`                    | boolean    | leave MPI lifecycle to coherent coupling  | `OFF`                   |
| `ESMF`                   | boolean    | enable ESMF wind-input coupling state     | `OFF`                   |
| `ADCIRC`                 | boolean    | accept the historical ADCIRC selector     | `OFF`                   |
| `OPENMP`                 | boolean    | enable build with OpenMP                  | `OFF`                   |
| `METIS`                  | boolean    | enable build with Metis                   | `OFF`                   |
| `NETCDF`                 | boolean    | enable build with netCDF                  | `OFF`                   |
| `TIMG`                   | boolean    | enable internal timing instrumentation    | `OFF`                   |
| `MATL4`                  | boolean    | enable MATLAB version 4 output            | `OFF`                   |
| `SWAN_NATIVE`            | boolean    | optimize for the CPU performing the build | `OFF`                   |
| `SWAN_LTO`               | boolean    | enable link-time optimization             | `ON`                    |
| `SWAN_PGO`               | string     | profile-guided optimization: `OFF`, `GENERATE`, `USE` | `OFF`       |
| `SWAN_ARCH`              | string     | gfortran `-march` target, e.g. `x86-64-v3` (AVX2) | empty (portable) |
| `SWAN_DEBUG_INVARIANTS`  | boolean    | enable diagnostic runtime invariant checks | `OFF`                   |
| `SWAN_RUNTIME_CHECKS`    | boolean    | compiler runtime checks (bounds, allocation) | `OFF`                 |
| `JAC`                    | boolean    | Jacobi instead of wavefront sweep exchange (MPI) | `OFF`             |
| `FFRO`                   | boolean    | fixed-front vertex ordering (unstructured, OpenMP) | `OFF`           |
| `SWAN_LEGACY_CRAY_IO`    | boolean    | preserved Cray sequential-I/O branch (not built in CI) | `OFF`       |
| `SWAN_LEGACY_SGI_IO`     | boolean    | preserved SGI I/O and unit-limit branch (not built in CI) | `OFF`    |
| `SWAN_DEC_SHARED_IO`     | boolean    | preserved DEC SHARED file-opening backend (not built in CI) | `OFF`  |
| `SWAN_MPIF_COMPAT`       | boolean    | preserved mpif.h-backed MPI module, with MPI or JAC (not built in CI) | `OFF` |
| `CMAKE_VERBOSE_MAKEFILE` | boolean    | provide verbose output of the build       | `OFF`                   |

For an optimized, portable OpenMP build, use:

```bash
cmake .. -GNinja -DOPENMP=ON
cmake --build . --parallel
```

`SWAN_NATIVE` is an optional, toolchain-dependent optimization that should
be benchmarked on representative cases before use. `SWAN_NATIVE`
may produce an executable that does not run on older or different CPU models.
Leave it disabled when distributing binaries. Neither option enables unsafe
floating-point transformations such as `-ffast-math`.

Measured with gfortran 16.2, neither option is worth its cost. Wider vector
instructions (`SWAN_NATIVE`, and `-march=x86-64-v3 -ffp-contract=off` as a
fixed AVX2 target) changed the run time of the Voordelta example and of a
small deck with the physics of the operational so-rp deck by less than 3%,
in either direction, on one core and on four (15 November 2026, commit
`2466aa4`, under Windows on the performance cores). The output was
byte-identical in every one of these builds.

`SWAN_LTO` is on by default, and a Release build with gfortran also passes
`-fno-trapping-math -fno-math-errno`. SWAN reads no floating-point exception
flags and no `errno`, so neither changes a result; the first lets gfortran
vectorise a choice between two reals, which it otherwise leaves scalar.
Together they made the operational so-rp deck 5% faster on four threads
(22 November 2026, under WSL2, three runs of each build in turn), with
byte-identical output on the 96 decks of
`doc/measurements/compare_builds.py`. On 13 November 2026 LTO alone had
given less than 1%. Where the compiler cannot do LTO, CMake says so and
builds without it; `-DSWAN_LTO=OFF` switches it off.

`SWAN_PGO` builds with profile-guided optimization (gfortran only).
`scripts/build_pgo.py --build DIR [--openmp]` does the three steps in one
build directory: a build with `GENERATE`, training runs of four example
decks, and a build with `USE`. On Voordelta that program was 4.6% faster on
one thread and 3.6% on four; on the operational so-rp deck it made no
difference (22 November 2026, under WSL2, runs of each build in turn). The
compiler then vectorises some loops differently, which can change the last
digit of the output, as between compilers.

`SWAN_DEBUG_INVARIANTS` enables additional internal consistency checks for
development and validation builds. Leave it disabled for production runs,
because the checks can alter compiler optimization and reduce performance.

The source is compiled in standard Fortran 2018 mode. Every collector file has
been split into subsystem modules, so the compiler checks every call; the
METIS C calls go through an explicit `BIND(C)` interface. See
[Modern Fortran status](doc/modern-fortran.md) for concrete before/after
examples and the measured diagnostic improvements.

For example, the following commands

```bash
cmake .. -GNinja -DNETCDF=ON -DMPI=ON
cmake --build .
```

will configure SWAN to be built created by Ninja that supports netCDF output and parallel computing using the MPI paradigm.
Note that CMake will check the availability of MPI and netCDF libraries within your environment.
Also note that netCDF libraries might be installed in a custom directory (e.g., `/home/your/name/netcdf`), which must then be a priori specified on the command line as follows:

```bash
export NetCDF_ROOT=/path/to/netcdf/root/directory
```

or

```bash
cmake .. [options] -DCMAKE_PREFIX_PATH=/path/to/netcdf/directory
```

so that CMake can find them. The same holds for Metis libraries, as follows:

```bash
export Metis_ROOT=/path/to/metis/root/directory
```

or

```bash
cmake .. [options] -DCMAKE_PREFIX_PATH=/path/to/metis/directory
```

Note: to define a path list with more than one prefixes use a semicolon as a separator.

The system default Fortran compiler (e.g., f77, g95) can be overwritten as follows

```bash
cmake .. [options] -DCMAKE_Fortran_COMPILER=/path/to/the/desired/compiler/including/the/name/of/compiler
```

To reproduce the stored test references, choose the reference compiler
explicitly, for instance `-DCMAKE_Fortran_COMPILER=gfortran-16` (16.2);
another compiler version can shift some outputs in the last digits.

Finally, if CMake fails to configure your project, then execute

```bash
cmake .. [options] -DCMAKE_VERBOSE_MAKEFILE=ON
```

which will generate detailed information that may provide some indications to debug the build process.

#### clean up the build files

To remove the build directory and all files that have been created after running `cmake --build .`, run at the top level of your project the following command:

```bash
cmake -P clobber.cmake
```

(The `-P` argument passed to CMake will execute a script *\<filename\>.cmake*.)

## getting started

*Note: before start using the SWAN package, it is suggested to first read
Chapters [2](https://swanmodel.sourceforge.io/online_doc/swanuse/node2.html#ch:defin) and
[3](https://swanmodel.sourceforge.io/online_doc/swanuse/node15.html#ch:inout)
of the [SWAN's User Guide](https://swanmodel.sourceforge.io/online_doc/swanuse/swanuse.html).*

#### run modes

There are three different modes in which you can run SWAN:

1. **serial**: for computers using one processor (recommended for small tests)
1. **parallel, shared (OpenMP)**: for shared memory systems (laptop/desktop using multiple processors)
1. **parallel, distributed (MPI)**:  for distributed memory systems (e.g., clusters, HPC)

See the above installation instructions for getting the proper executable.

#### how to run

The general run procedure is as follows:

1. complete or modify your command file `INPUT`
1. run the SWAN model:
   ```bash
   ./swan.exe
   ```
1. check the created `PRINT` file for warning and error messages
1. repeat if needed

For faster simulation on a cluster, replace the run command by

```bash
mpirun -np <n> swan.exe
```

with `<n>` the number of desired MPI processes.

The above procedure can be done automatically using the script `/bin/swanrun` (or `\bin\swanrun.bat` in case of Windows), provided that the
environment variable `PATH` has been adapted by including the path of the `/bin` directory.

For more details, consult the [Implementation manual](https://swanmodel.sourceforge.io/online_doc/swanimp/node12.html).

#### has a stationary run converged?

Upstream supports both `ACCUR` and the default criterion `STOPC`. Both judge
how the iterations progress; `STOPC` also takes the curvature into account.
Small changes do not guarantee that the final solution has been reached.
Raising `MXITST` alone does not prevent an early stop.

On request the fork can print an additional balance measure. Without
`RESIDUAL` it is not computed. `RESIDUAL 0` only switches the measurement on;
a positive value adds a stopping threshold, for example:

```
NUMERIC STOPC STAT MXITST=100 ALFA=0.01 RESIDUAL 0
```

This keyword is an extension of the fork, not an upstream setting. The
measure has a floor that depends on the deck, and guarantees no accuracy in
Hs, period or direction. For now, use it as a research aid. Background:
[balance-residual-design.md](doc/balance-residual-design.md).

The residual often stalls well above rounding level, and then `ALFA` only hides
that. A main cause is the DIA of the quadruplets, which drives a two-cycle in
the high-frequency tail of the spectrum. The semi-implicit DIA
(`QUADRUPLET 1`) is meant to damp that, but upstream it converges to another
balance and damps 248 times too weakly. The fork corrects it (BF-62), so a
deck with

```
QUADRUPLET 1
NUMERIC STOPC STAT MXITST=50 ALFA=0.
```

reaches the answer of the explicit DIA (`QUADRUPLET 2`) without `ALFA`, on
test channels and the Voordelta case in 2 to 5 times less work. On the so-rp
case it gains little, because there something else keeps the residual up.
One iteration costs about 1.5 times as much as with `QUADRUPLET 2`. Keep the
limiter: without it the iteration can diverge. `QUADRUPLET 1 UPSTREAM` gives
the upstream form.

A second fork option judges the change of Hs that is still to come instead
of the change of the last iteration. With `EXTRAP [nstep]` the fork stores Hs
every [nstep] iterations (default 10) and estimates from three such
checkpoints, per grid point, how much Hs will still change if the iteration
keeps converging at the rate it shows (a geometric series). The iteration
only stops once that estimate is within [dabs] or [drel] in [npnts] percent
of the wet points as well. A change that does not shrink, steady, growing or
a swing that does not get smaller, counts as going on for 100 more blocks;
so a drift of less than 1/100 of the tolerance per block still passes. For
example:

```
NUMERIC STOPC STAT MXITST=600 ALFA=0.01 EXTRAP 10
```

On `quad_dia1` this deck stops after 340 instead of 40 iterations, with Hs
within 4 mm of the converged value instead of 0.52 m below it. The estimate
is not a bound: an iteration that slows down by itself, or a slow mode under
a fast one, can still stop it too early. It makes a false stop much less
likely, it does not prove convergence, `MXITST` still ends the run, and the option exists for regular
and curvilinear grids only. Background: `src/swan_stop_extrapolation.f90`.

A stationary computation leaves out the grid points that have settled
(`FREEZE [tol]`, on by default with a relative tolerance of 1E-4). After
each iteration from the third on, a grid point whose significant wave
height changed by less than [tol], and so did that of its eight neighbours,
is left out of the next iteration; it keeps its spectrum and the quantities
of its last computation (also its source-term budget and its balance
residual). Every fifth iteration computes all points. [tol] is never taken
larger than a hundredth of the `[drel]` of the stopping criterion, so a deck
that asks for a stricter criterion than the default 0.01 gets a stricter
test. With the extrapolated stopping test (`EXTRAP`) it is off, because that
test judges the change of Hs that a point left out would not show; with
Anderson acceleration (`ANDERSON`), which changes the spectrum of every
point after an iteration; and on a repeating grid, where the neighbours of
a point at the edge lie at the other side. On the operational so-rp deck,
under Windows on the performance cores, the run took 2.3% less time on one
worker and 2.6% less on two, beyond the spread of the runs, and as much as
without it on four and six; Voordelta was as fast with and without it
(22 November 2026). Hs moves by 0.2 mm rms (at most 4 mm) against a run
without it, while that run itself lies 31 mm rms from a run of 80
iterations; with the same 38 iterations. `NUMERIC ... FREEZE 0` switches it
off.

In a nonstationary computation the same option leaves out the grid points
without waves. A point is left out of a sweep when it has no wind and its
spectrum, and every spectrum its update reads (the new action density of
the point and of its upwind points, the old one of the point and its
neighbours), has no bin above the level at which a spectrum with all its
bins at that level would have a significant wave height of [tol] metres
(with the defaults 0.1 mm). The decision is made when the sweep reaches the
point, so waves that come in from upwind in the same time step, also after
a jump of the boundary, wake the point up at once. A point that is left out
keeps bins below that level where its update would also have given bins
below it, so Hs changes by no more than about [tol]. On Voordelta run
nonstationary from rest without wind (20 steps of 2 minutes, four threads)
a third of the point updates were left out, Hs moved by at most 0.002 mm,
and the run used a sixth less processor time (24 November 2026, under
Linux on a machine that was busy with other work, so without a wall-clock
time; doc/speed-opportunities.md names the commit). `FREEZE 0` switches
this off as well.

A third fork option gives the iteration a better start. With
`COARSE [factor]` a stationary computation on a regular or curvilinear grid
first solves the same problem on every [factor]-th grid line. That solution,
interpolated to the full grid, then takes the place of the second-generation
first guess that SWAN starts from. For example:

```
NUMERIC STOPC STAT MXITST=600 ALFA=0.01 EXTRAP 10 COARSE 2
```

The start is meant to change how many iterations a run needs, not where
it ends. It helps where the whole iteration is slow, as under `ALFA`: the
test model `sphys`, with the numerics of the so-rp deck and `EXTRAP 10`,
needs 70 instead of 100 iterations, and the operational so-rp deck with
`COARSE 4` stops after 25 instead of 38, on average no further from a run of
160 iterations than without the option. With the default numerics it gains
nothing: on the Voordelta case the run is as far from its answer after any
number of iterations as without the option, and the coarse computation
comes on top. Where the coarse grid does not resolve the domain, a pond, a
channel, the points along the coast, the first guess of SWAN stays; PRINT
says at how many grid points the coarse solution was used. Behind a dam or a
shoal that the coarse grid does not see, the start can still be off, and
the stopping criterion can stop the run before that is gone. On so-rp a
group of some hundred grid points behind such a shoal, where the plain run
itself still moves by 0.3 m between 80 and 160 iterations, lies up to 1.1 m
elsewhere after 160 iterations with `COARSE 2`, and three output points near
it up to 19 cm. With `COARSE 4` the output points are within 3 mm, but for
one of the six at which the plain run has not settled either (16 mm). So
check a new deck and factor against a run that is forced to go on
(`NPNTS=101`).
The option is ignored, with a warning, in a nonstationary or
one-dimensional run, on an unstructured grid, under MPI, and with set-up,
QCM, exact quadruplets, Bragg scattering or surf beat. Background:
`src/swan_coarse_solution.f90` and `src/swan_coarse_init.f90`.

The [convergence check](so-rp_swan/matrix/convergence_check.py) uses only
upstream input for its references: `NPNTS=101` forces two runs to iterate N
and 2N times. Their difference counts per point as uncertainty; the script
gives a verdict only if the deviation of the operational run lies clearly
above or below the limit even with that uncertainty. `inconclusive` means
there is not enough evidence, and gives a non-zero exit code.

#### quick smoke test

A small stationary example is available in [`examples/quick_test`](examples/quick_test).
It exercises the regular grid, bathymetry input, boundary waves, wind and output
pipeline, and is sized to finish well within three minutes on typical hardware.
See the example README for Windows and Unix run instructions.

Two compact nonstationary examples are available in
[`examples/nonstationary`](examples/nonstationary). They apply a time-varying
wind to comparable regular and unstructured grids, with time-dependent block
and point output.

A substantially larger, geographically realistic example is available in
[`examples/voordelta`](examples/voordelta). It covers a 65 x 70 km domain on
public Rijkswaterstaat bathymetry and documents the source data and model
limitations. Its `run_mpi.py` runner builds on the same case to demonstrate and
verify execution with multiple MPI processes.

Focused nonlinear-interaction examples are available in
[`examples/nonlinear_interactions`](examples/nonlinear_interactions). They
compare DIA and exact XNL quadruplets, DCTA and FTIM triads over a submerged
bar, and a combined ocean-to-nearshore run in which both source terms are
active. The runner validates spectra and source terms and creates comparison
figures.

## documentation

See

1. the [SWAN website](https://swanmodel.sourceforge.io/) for general information
1. the [SWAN documentation](https://delftwaves.github.io/swan-docs/) that provides the user manual, scientific/technical documentation and many more
1. the [SWAN settings](https://swanmodel.sourceforge.io/settings/settings.htm) page for an overview of the source term packages
1. the [RWS bugfix inventory](doc/bug-fixes-vs-tu-delft-41.51.md) for the
   repairs in this fork relative to the latest fetched TU Delft 41.51 source
1. the [SWAN development tools](doc/tools.md) for the local compiler, profiler
   and test tool paths under WSL and Windows

## bugs and questions

For bug reports please send to the [SourceForge mailing list](http://sourceforge.net/mail/?group_id=384349).


<small>&copy; Copyright 2026  Marcel Zijlema</small>
