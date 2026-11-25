# The gates, and how to choose them

These rules were part of AGENTS.md until 25 November 2026. While working, the
check is `scripts/quick_check.py` (AGENTS.md, "Verification"); the gates below
run once per change set, before it is merged.

The full breadth runs **once per change set, before it is merged**
(in CI, or locally if CI is not available), not after every step. Note that
CTest compares with a relative tolerance of `1e-3`, so a green CTest does not
show byte-identical output; `scripts/quick_check.py` tells both.

Before merging, not every change needs the full breadth (serial + OpenMP + MPI + strict). For each change set, use `python3 scripts/select_gates.py --base <commit the branch started from>` to find which gates the change can break, and run only those, with the commands it prints. Those commands expect the build directories `build`, `build-modernization-openmp` and `build-modernization-mpi`, configured with gfortran-16 (Release; the second with `-DOPENMP=ON`, the third with `-DMPI=ON`). The default base `HEAD` only sees uncommitted work, so on a clean branch it selects nothing:

- MPI only for paths that touch MPI: source with mpi/parall/metis/coh/esmf/adcirc in the name, source that calls the parallel layer (a reduction, gather, broadcast or exchange, or the subdomain edge flags), MPI tests, toolchain/CMake. A deck or physics change without a code difference behaves under MPI exactly as in serial on the same code.
- strict only for source or toolchain changes, or a change to its verdicts. Docs or comments only: no gates.
- upstream_delta for anything that can shift the output of a deck (source, toolchain, decks, the inventory itself). That gate runs every deck (the four heavy ones only with `--include-skipped`) through its own build of the pinned TU Delft source (`43e9bbb`) and through the fork, and checks the result against `doc/upstream-delta.json`: every difference must have a BF number, or name a deliberate choice of the fork that the inventory describes (abrupt underflow, the rotation in the non-collinear DCTA on a full circle of directions, and the order of three sums in the ST6 source terms). For a deck that already differs, the inventory also keeps a fingerprint (SHA-256) of each fork output file, so that a new change in such a deck fails the gate as well, and a fork that crashes or writes nothing is never an accepted difference. The inventory itself is checked on every commit in the pytest gate; the measured half runs under `SWAN_UPSTREAM_DELTA=1` and needs a one-off upstream build in `.upstream/build_O3_gfortran<version>`, with the same compiler as the fork build and at `-O3`, because both the optimisation level and the compiler version change output (use a path without a hyphen, because upstream `switch.pl` loops forever on one).
- Unknown paths safely choose everything; never silently nothing.
- Skipped gates stay at their last green commit. Mention that commit with the change, so the release claim stays traceable.

**Against measurements: the validation suite.** The gates above compare the
fork with itself, with upstream or with an analytical solution; none says
whether SWAN comes close to what was measured. `scripts/validate.py` runs the
cases in `validation/cases/` (field data, downloaded or local) and scores Hm0,
Tm01 and Tm-1,0 against the buoys, next to a recorded baseline and, if given,
next to upstream and RWS 41.31A.1 on the same case. It is not a gate and not
part of the normal test run; run it on purpose for a change that is meant to
change the physics or the numerics, and before a release
(`SWAN_VALIDATION=1 python3 -m pytest tests/test_validation.py`, or the
script itself for the side-by-side report). Only its manifests and runner are
checked at every commit. [validation/README.md](../validation/README.md) says
what a verdict means, how to add a case, and which cases are waiting for
their data.
