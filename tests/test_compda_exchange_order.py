"""The COMPDA exchange of an unstructured run must wait for the master thread.

At the end of every iteration SwanCompUnstruc lets the master thread write
the source terms of the test points and, with test output, do reductions
over the grid. Right after that, one thread exchanges COMPDA with the
neighbouring MPI processes. Without a barrier between the two, a worker
starts the exchange and writes the ghost rows of COMPDA while the master
still reads COMPDA.

No output shows this. The exchange writes into the ghost rows the values
they already have where the master reads them (the depth), so a run without
the barrier gives the same files: 40 runs of the hybrid test deck on two
ranks with eight threads were byte-identical to one thread, PRINT file
included (3 December 2026, with the barrier taken out). The hybrid
test test_mpi_unstructured_compda_exchange.py therefore cannot see a missing
barrier; it guards that such a run does not depend on the thread count.

What can be checked is the order itself, in the source. This test reads
SwanCompUnstruc.f90 and requires that the last OpenMP directive before the
single region of the COMPDA exchange is a barrier. It also takes the
barrier out of the text it read and requires that the check then fails, so
that the check cannot pass by looking at the wrong place.
"""
from __future__ import annotations

import re
from pathlib import Path

SOURCE = Path(__file__).resolve().parent.parent / "src" / "SwanCompUnstruc.f90"
EXCHANGE = "call metis_exchange_real_2d(compda)"
DIRECTIVE = re.compile(r"^\s*!\$omp\s+(.+?)\s*$", re.IGNORECASE)


def directives_before_exchange(text: str) -> list[tuple[int, str]]:
    """The OpenMP directives before the COMPDA exchange, nearest first."""
    lines = text.splitlines()
    calls = [number for number, line in enumerate(lines) if EXCHANGE in line.lower()]
    assert len(calls) == 1, f"expected one COMPDA exchange, found {len(calls)}"
    found = []
    for number in range(calls[0] - 1, -1, -1):
        match = DIRECTIVE.match(lines[number])
        if match:
            found.append((number, " ".join(match.group(1).lower().split())))
    return found


def exchange_waits_for_master(text: str) -> bool:
    before = directives_before_exchange(text)
    return (len(before) >= 3 and before[0][1] == "single"
            and before[1][1] == "barrier" and before[2][1] == "end master")


def test_compda_exchange_follows_a_barrier():
    text = SOURCE.read_text(encoding="utf-8")
    assert exchange_waits_for_master(text), directives_before_exchange(text)[:3]


def test_the_check_sees_a_missing_barrier():
    text = SOURCE.read_text(encoding="utf-8")
    barrier = directives_before_exchange(text)[1]
    assert barrier[1] == "barrier"
    lines = text.splitlines()
    del lines[barrier[0]]
    assert not exchange_waits_for_master("\n".join(lines))
