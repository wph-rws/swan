"""A test point must not change the result where a point falls dry.

With TEST POINTS, SWCOMP visits the dry points in the sweep, as upstream does,
and SWOMPU clears the spectrum of a dry point when the sweep reaches it. A
point that falls dry in a time step still holds the spectrum of the step
before until then, and a wet neighbour could read it first: the first-order
scheme a wet point falls back to next to a dry one reads its upwind
neighbours. Without test points the fork clears the dry points before the
sweeps. So a run gave other results with a test point than without one. The
dry points are now cleared before the sweeps in both cases (BF-76). Upstream
always takes the route through every point and reads the old waves as well.

The deck: a nonstationary run on a 20 x 12 grid with a slope, a current and a
water level that falls 6.5 m below the still level and rises again, so that
the shallow east part falls dry and floods; the wave field is written every
10 minutes. It is run without and with a test point, on one and on four
threads, and the wave field must be the same to the last digit.
"""
from __future__ import annotations

import math
import os
import subprocess
from pathlib import Path

from swan_executable import swan_executable

NX, NY = 20, 12
LEVELS = [0.0, 0.8, 0.8, -6.5, -6.5, 0.5]       # every 6 minutes from 00:00

DECK = """PROJECT 'TPDRY' '001'
SET LEVEL 0.0 NAUTICAL
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0. 0. 0. 7000.0 6600.0 20 12 CIRCLE 36 0.04 1.0 24
INPGRID BOTTOM REGULAR -500. -500. 0. 20 12 400. 640.
READINP BOTTOM 1.0 'bot.bot' 3 0 FREE
INPGRID CURRENT REGULAR -500. -500. 0. 20 12 400. 640.
READINP CURRENT 1.0 'cur.dat' 3 0 FREE
INPGRID WLEVEL REGULAR 0. 0. 0. 2 1 3500. 6600. NONSTATIONARY 20260101.000000 6 MIN 20260101.003000
READINP WLEVEL 1.0 'wlev.dat' 3 0 1 FREE
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 2.0 9.0 250.0 25.0
BOUNDSPEC SIDE SOUTH CONSTANT PAR 2.0 9.0 250.0 25.0
INITIAL PAR 0.5 5.0 250.0 25.0
GEN3 KOMEN
WIND 12. 260.
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
NUMERIC STOPC NONSTAT MXITNS=3
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN DIR TM01  OUTPUT 20260101.000000 10 MIN
{test}COMPUTE NONSTATIONARY 20260101.000000 2 MIN 20260101.003000
STOP
"""


def rows(value) -> str:
    return "\n".join(" ".join(f"{value(i, j):.3f}" for i in range(NX + 1)) for j in range(NY + 1)) + "\n"


def depth(x: float, y: float) -> float:
    d = 4.0 + 14.0 * (1 - x) + 5.0 * y - 6.0 * math.exp(-((x - 0.55) ** 2 + (y - 0.5) ** 2) / 0.03)
    return max(d, 1.5)


def run(directory: Path, test_point: bool, threads: int) -> bytes:
    directory.mkdir()
    (directory / "bot.bot").write_text(rows(lambda i, j: depth(i / NX, j / NY)))
    (directory / "cur.dat").write_text(rows(lambda i, j: 0.5 * math.sin(math.pi * j / NY) + 0.1 * i / NX)
                                       + rows(lambda i, j: -0.3 + 0.2 * i / NX))
    (directory / "wlev.dat").write_text("".join(
        f"20260101.00{6 * k:02d}00\n{h:.2f} {h:.2f} {h:.2f}\n{h:.2f} {h:.2f} {h:.2f}\n" for k, h in enumerate(LEVELS)))
    test = "TEST 1 0 POINTS XY 3500. 3300. S1D 'test.spc'\n" if test_point else ""
    (directory / "INPUT").write_text(DECK.format(test=test))
    result = subprocess.run([swan_executable()], cwd=directory, capture_output=True, text=True, timeout=300,
                            env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
    assert result.returncode == 0 and (directory / "norm_end").exists(), \
        (directory / "PRINT").read_text(errors="replace")[-2000:]
    return (directory / "hs.blk").read_bytes()


def test_a_test_point_does_not_change_the_result_where_points_fall_dry(tmp_path):
    reference = run(tmp_path / "plain-1", False, 1)
    assert b"-0.9000E+01" in reference, "no point fell dry: the deck no longer tests what it should"
    for test_point, threads in ((True, 1), (False, 4), (True, 4)):
        other = run(tmp_path / f"{'test' if test_point else 'plain'}-{threads}", test_point, threads)
        assert other == reference, f"test point {test_point}, {threads} threads: other wave field"
