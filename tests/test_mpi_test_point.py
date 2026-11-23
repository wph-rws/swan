#!/usr/bin/env python3
"""Gate: a test point inside one MPI subdomain must not change the run.

TEST POINTS counts only the points that lie in a process's own subdomain, so
NPTST differs between processes. Two choices of SWCOMP depend on whether
there is a test point, and both decide on communication that every process
must make alike, so SWCOMP asks whether any process has one:

- a nonstationary step of one iteration under STOPC leaves out the accuracy
  test (SWSTPC), which reduces over all processes, unless there is a test
  point;
- FREEZE (stationary) is off with a test point, and it decides which wave
  heights the processes exchange with their neighbours.

This gate runs a nonstationary deck and a stationary one, each with one test
point, on one process and on two, with a time limit, and checks that the
two-process run ends and gives the wave heights of the one-process run.

Use as a gate:
    python3 tests/test_mpi_test_point.py --swan-executable EXE --mpi-exec mpiexec
        [--jacobi] --work-directory DIR
Without binaries, pytest runs the plain ``test_*`` functions.
"""

from __future__ import annotations

import argparse
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
NONSTATIONARY = REPO / "examples" / "nonstationary" / "regular"
STATIONARY = REPO / "examples" / "quick_test"
TIME_LIMIT = 120          # s; both decks take about a second
JACOBI_TOLERANCE = 0.05   # m, as in test_mpi_edges.py


def with_test_point(deck: str, point: str) -> str:
    """Put a TEST command with one point in front of COMPUTE."""
    lines = deck.splitlines()
    at = next(i for i, line in enumerate(lines) if line.strip().upper().startswith("COMP"))
    lines.insert(at, f"TEST 1,0 POINTS IJ {point}")
    return "\n".join(lines) + "\n"


def stage(work: Path, case: str) -> Path:
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    if case == "nonstationary":
        for name in ("bottom.bot", "wind.wnd"):
            shutil.copy2(NONSTATIONARY / name, work / name)
        deck = with_test_point((NONSTATIONARY / "nonstationary_regular.swn").read_text(), "5 4")
    else:
        shutil.copy2(STATIONARY / "bottom.bot", work / "bottom.bot")
        deck = with_test_point((STATIONARY / "quick_test.swn").read_text(), "5 4")
    (work / "INPUT").write_text(deck)
    return work


def block_name(case: str) -> str:
    return "nonstationary_regular_hs.blk" if case == "nonstationary" else "quick_test_hs.blk"


def run(exe: str, mpi_exec: str, flag: str, processes: int, work: Path) -> str | None:
    command = [exe] if processes == 1 else [mpi_exec, flag, str(processes), exe]
    try:
        done = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=TIME_LIMIT)
    except subprocess.TimeoutExpired:
        return f"no end within {TIME_LIMIT} s"
    if done.returncode != 0:
        return f"exit code {done.returncode}"
    return None


def largest_difference(a: list[float], b: list[float]) -> float:
    if len(a) != len(b):
        raise ValueError(f"blocks of {len(a)} and {len(b)} values")
    return max(abs(x - y) for x, y in zip(a, b))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--swan-executable", required=True)
    parser.add_argument("--mpi-exec", required=True)
    parser.add_argument("--mpi-numproc-flag", default="-n")
    parser.add_argument("--processes", type=int, default=2)
    parser.add_argument("--jacobi", action="store_true",
                        help="the build uses the Jacobi exchange (-DJAC=ON)")
    parser.add_argument("--work-directory", default=None)
    args = parser.parse_args()
    base = Path(args.work_directory or tempfile.mkdtemp(prefix="swan-mpi-test-point-"))
    allowed = JACOBI_TOLERANCE if args.jacobi else 0.

    failures = []
    for case in ("nonstationary", "stationary"):
        blocks = {}
        for processes in (1, args.processes):
            work = stage(base / f"{case}-np{processes}", case)
            problem = run(args.swan_executable, args.mpi_exec, args.mpi_numproc_flag, processes, work)
            if problem:
                failures.append(f"{case}, {processes} processes: {problem}")
                break
            blocks[processes] = [float(v) for v in (work / block_name(case)).read_text().split()]
            if not all(math.isfinite(v) for v in blocks[processes]):
                failures.append(f"{case}, {processes} processes: Hs is not finite")
                break
        if len(blocks) == 2:
            difference = largest_difference(blocks[1], blocks[args.processes])
            if difference > allowed:
                failures.append(f"{case}: Hs on {args.processes} processes differs by "
                                f"{difference:.4f} m from one process (allowed {allowed} m)")
    for failure in failures:
        print("FAIL:", failure)
    if not failures:
        print(f"both decks end on 1 and {args.processes} processes with a test point, "
              "with the same wave heights")
    return 1 if failures else 0


def test_test_point_goes_in_front_of_compute():
    deck = "PROJECT 'X' '1'\nGEN3\nCOMPUTE\nSTOP\n"
    assert with_test_point(deck, "5 4").splitlines()[2] == "TEST 1,0 POINTS IJ 5 4"


def test_largest_difference_rejects_blocks_of_another_size():
    try:
        largest_difference([1.0, 2.0], [1.0])
    except ValueError:
        return
    raise AssertionError("blocks of different sizes were compared")


if __name__ == "__main__":
    sys.exit(main())
