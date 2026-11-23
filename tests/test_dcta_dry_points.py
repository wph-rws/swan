"""A dry point must not give the DCTA triads a NaN that wave set-up can wake.

FAC3WW computes the DCTA coefficients per grid point. At a dry point upstream
sets the wave number to -1 and goes on, and (-1)**P with the non-integer
power P is NaN. With wave set-up the depth changes during the iteration
(FAC3WW is called again), so a point that was dry when the coefficients were
made can be wet when the source terms use them: the NaN enters the action
density, the radiation stress, the set-up and the water depth. Upstream then
writes NaN depth, set-up and wave height near the waterline and ends with
exit code 0; the fork stopped with "water depth is NaN". A dry point now gets
no triad coupling (BF-72).

The deck is a small copy of the GLOBEX flume: irregular waves on a 1:80
beach, breaking, the default triads (DCTA) and set-up.
"""
from __future__ import annotations

import math
import subprocess

from swan_executable import swan_executable

DECK = """PROJECT 'BF72' '1D'
SET DEPMIN 0.005
MODE STATIONARY ONEDIMENSIONAL
CGRID REGULAR 0. 0. 0. 90. 0. 450 0 SECTOR -45. 45. 30 0.15 3.0 32
INPGRID BOTTOM REGULAR 0. 0. 0. 450 0 0.2 1.
READINP BOTTOM 1. 'beach.bot' 1 0 FREE
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 0.10 1.58 0. 5.
GEN3
OFF QUADRUPL
BREAKING
TRIAD
SETUP
CURVE 'C' 0. 0. 450 90. 0.
TABLE 'C' NOHEAD 'beach.tab' XP DEPTH SETUP HSIGN
COMPUTE
STOP
"""


def test_dcta_with_setup_stays_finite_at_the_waterline(tmp_path):
    depths = [0.85 if x < 16.57 else 0.85 - (x - 16.57) / 80.0 for x in (0.2 * i for i in range(451))]
    (tmp_path / "beach.bot").write_text("".join(f"{d:.4f}\n" for d in depths))
    (tmp_path / "INPUT").write_text(DECK)
    result = subprocess.run([swan_executable()], cwd=tmp_path, capture_output=True, text=True, timeout=120)
    report = (tmp_path / "PRINT").read_text(errors="replace")
    assert result.returncode == 0, report[-2000:]
    rows = [[float(v) for v in line.split()] for line in (tmp_path / "beach.tab").read_text().splitlines()]
    assert len(rows) == 451
    assert all(math.isfinite(v) for row in rows for v in row), "NaN in depth, set-up or wave height"
    # the set-up near the waterline is a few millimetres, positive, as on the GLOBEX beach
    wet = [row for row in rows if row[1] > 0.02]
    assert 0.0 < wet[-1][2] < 0.02
