"""Asking for the source-term budget must not change the waves.

The budget (DISS, GENE, REDI, PROPA, RADS, ...) is only bookkeeping of the
source terms. Each test runs one deck twice, once without and once with
budget quantities in the output (a set of points, a curve, a frame and a
BLOCK of DISS on the computational grid), and the wave field must be equal,
byte for byte.
"""
from pathlib import Path
import math
import os
import re
import subprocess

import pytest

from swan_executable import swan_executable

NX, NY = 24, 16
LX, LY = 7200.0, 6400.0
BUDGETS = "DISS LEA QB GENE GENW REDI REDQ REDT PROPA PROPX PROPT PROPS RADS DISB DISSU DISW"


def _depth(x, y):
    """A slope from 18 m to 3 m, a shoal, and an island of land."""
    d = 3.0 + 15.0 * (1 - x) - 6.0 * math.exp(-((x - 0.5) ** 2 + (y - 0.4) ** 2) / 0.02)
    if (x - 0.75) ** 2 + (y - 0.7) ** 2 < 0.01:
        return -2.0
    return max(d, 1.5)


def _rows(value):
    return "\n".join(" ".join(f"{value(i, j):.3f}" for i in range(NX + 1)) for j in range(NY + 1)) + "\n"


def _deck(work, everywhere, curvilinear=False, nonstationary=False, current=False):
    work.mkdir(parents=True)
    (work / "bot.bot").write_text(_rows(lambda i, j: _depth(i / NX, j / NY)))
    if curvilinear:
        (work / "grid.crd").write_text(
            _rows(lambda i, j: LX * i / NX + 140.0 * math.sin(math.pi * j / NY))
            + _rows(lambda i, j: LY * j / NY + 110.0 * math.sin(math.pi * i / NX)))
        grid = (f"CGRID CURVILINEAR {NX} {NY} CIRCLE 36 0.04 1.0 24\n"
                "READGRID COORDINATES 1. 'grid.crd' 3 0 0 FREE")
        west, south = f"SEGMENT IJ 0 0 0 {NY}", f"SEGMENT IJ 0 0 {NX} 0"
    else:
        grid = f"CGRID REGULAR 0. 0. 0. {LX} {LY} {NX} {NY} CIRCLE 36 0.04 1.0 24"
        west, south = "SIDE WEST", "SIDE SOUTH"
    bottom = f"REGULAR -300. -300. 0. {NX} {NY} {LX / NX * 1.1:.3f} {LY / NY * 1.1:.3f}"
    flow = ""
    if current:
        (work / "cur.dat").write_text(_rows(lambda i, j: 0.4 * math.sin(math.pi * j / NY))
                                      + _rows(lambda i, j: -0.2 + 0.2 * i / NX))
        flow = f"INPGRID CURRENT {bottom}\nREADINP CURRENT 1.0 'cur.dat' 3 0 FREE"
    when = " OUTPUT 20260101.000000 10 MIN" if nonstationary else ""
    extra = f"BLOCK 'COMPGRID' NOHEADER 'all.blk' LAYOUT 3 DISS{when}\n" if everywhere else ""
    if nonstationary:
        mode, start = "MODE NONSTATIONARY TWODIMENSIONAL", "INITIAL PAR 0.5 5.0 250.0 25.0"
        compute = "COMPUTE NONSTATIONARY 20260101.000000 2 MIN 20260101.002000"
        numeric = ""
    else:
        mode, start = "MODE STATIONARY TWODIMENSIONAL", ""
        compute = "COMPUTE"
        numeric = "NUMERIC STOPC NPNTS=101 STAT MXITST=8"
    (work / "INPUT").write_text(f"""PROJECT 'BUDGET' '001'
SET LEVEL 0.0 NAUTICAL
{mode}
COORDINATES CARTESIAN
{grid}
INPGRID BOTTOM {bottom}
READINP BOTTOM 1.0 'bot.bot' 3 0 FREE
{flow}
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC {west} CONSTANT PAR 2.0 8.0 250.0 25.0
BOUNDSPEC {south} CONSTANT PAR 2.0 8.0 250.0 25.0
{start}
GEN3 KOMEN
WIND 14. 250.
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
TRIAD
OBSTACLE TRANS 0.4 REFL 0.2 LINE 3600. 800. 3600. 3200.
{numeric}
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN TM01{when}
POINTS 'P' 1000. 1000. 3550. 2000. 3650. 2000. 5400. 4500. 7150. 6350. 9000. 9000. 0. 0.
TABLE 'P' HEADER 'p.tab' XP YP {BUDGETS}{when}
CURVE 'C' 500. 5500. 12 6500. 600.
TABLE 'C' NOHEADER 'c.tab' DISS QB RADS{when}
FRAME 'F' 4000. 2500. 0. 2000. 1500. 8 6
BLOCK 'F' NOHEADER 'f.blk' LAYOUT 3 DISS GENE REDI{when}
{extra}{compute}
STOP
""")


def _run(work):
    proc = subprocess.run([swan_executable()], cwd=work, capture_output=True, text=True,
                          env=dict(os.environ, OMP_NUM_THREADS="2"), timeout=300)
    report = (work / "PRINT").read_text(errors="replace")
    assert proc.returncode == 0, report[-2000:]
    return report


CASES = {
    "regular": {},
    "curvilinear": {"curvilinear": True},
    "current": {"current": True},
    "nonstationary": {"nonstationary": True},
}



@pytest.mark.parametrize("case", sorted(CASES))
def test_wave_field_does_not_depend_on_budget_output(tmp_path, case):
    """Asking for the budget must not change the waves themselves.

    The budget is only bookkeeping. Between 21 and 22 November 2026 the DIA
    had two branches that rounded differently, and the one taken depended on
    whether the output asked for the redistribution budget, so that HSIGN
    changed in the last digit when a deck asked for REDI or RADS.
    """
    options = CASES[case]
    _deck(tmp_path / "plain", everywhere=False, **options)
    _deck(tmp_path / "budget", everywhere=True, **options)
    deck = (tmp_path / "plain" / "INPUT").read_text()
    deck = "\n".join(line for line in deck.splitlines()
                     if not line.startswith(("TABLE 'P'", "TABLE 'C'", "BLOCK 'F'")))
    (tmp_path / "plain" / "INPUT").write_text(deck + "\n")
    _run(tmp_path / "plain")
    _run(tmp_path / "budget")
    assert (tmp_path / "plain" / "hs.blk").read_bytes() == (tmp_path / "budget" / "hs.blk").read_bytes()
