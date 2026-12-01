#!/usr/bin/env python3
"""A hybrid unstructured run with a test point must not depend on the thread count.

The test point makes the master thread write source diagnostics at the end
of every iteration, just before one thread exchanges COMPDA with the other
MPI process. The wave field and the source output must agree between one,
four and eight threads and between repeated runs.

This test does not show a missing barrier between those two steps: without
the barrier the files are the same, 40 runs out of 40. The order itself is
checked in the source by test_compda_exchange_order.py.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from test_mpi_unstructured_partition import CASE, stage


def run(swan: Path, mpi: str, numproc_flag: str, work: Path,
        threads: int) -> tuple[bytes, bytes]:
    stage(CASE, work)
    deck = (work / "INPUT").read_text()
    deck = deck.replace("COMPUTE NONSTATIONARY",
                        "TEST 30 0 POINTS XY 1000.0 500.0 S1D 'sources.spc'\n"
                        "COMPUTE NONSTATIONARY")
    (work / "INPUT").write_text(deck)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads),
               OMPI_MCA_pml="ob1", OMPI_MCA_btl="self,sm",
               OMPI_MCA_mtl="^ofi", OMPI_MCA_osc="^ucx")
    result = subprocess.run([mpi, numproc_flag, "2", str(swan)], cwd=work,
                            env=env, capture_output=True, text=True, timeout=120)
    prints = "\n".join(p.read_text(errors="replace") for p in work.glob("PRINT*"))
    assert result.returncode == 0, (result.stderr + prints)[-3000:]
    assert (work / "norm_end").is_file(), prints[-3000:]
    #  Under MPI every rank writes the test output of its own part of the
    #  grid, as sources.spc-001, sources.spc-002 and so on.
    sources = sorted(work.glob("sources.spc-*"))
    assert sources, "no test output of the source terms"
    return ((work / "nonstationary_unstructured_hs.blk").read_bytes(),
            b"".join(path.read_bytes() for path in sources))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--swan-executable", required=True, type=Path)
    parser.add_argument("--mpi-exec", required=True)
    parser.add_argument("--mpi-numproc-flag", default="-n")
    parser.add_argument("--work-directory", required=True, type=Path)
    args = parser.parse_args()
    shutil.rmtree(args.work_directory, ignore_errors=True)
    args.work_directory.mkdir(parents=True)
    reference = run(args.swan_executable, args.mpi_exec, args.mpi_numproc_flag,
                    args.work_directory / "one", 1)
    for threads in (4, 8, 8, 8):
        work = args.work_directory / f"run_{threads}_{len(list(args.work_directory.iterdir()))}"
        assert run(args.swan_executable, args.mpi_exec,
                   args.mpi_numproc_flag, work, threads) == reference


if __name__ == "__main__":
    main()
