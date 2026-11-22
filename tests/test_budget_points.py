"""The source-term budget is computed only where the output reads it
(src/swan_budget_points.f90, MARK_BUDGET_POINTS in src/swanout1.f90).

An output request for a quantity of the budget (DISS, GENE, REDI, PROPA,
RADS, ...) used to make SWAN work out the budget at every visit of every grid
point. Now it is worked out only at the grid points around the output
locations. The saving must not change any output: where the budget is
computed, it is computed as before.

Each test runs one deck twice: once as it is, with the budget asked for at a
set of points, along a curve and on a frame that covers part of the grid;
and once with an extra BLOCK of DISS on the computational grid, which makes
SWAN compute the budget everywhere, as before. Every output file of the first
run must be equal, byte for byte, to the same file of the second.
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
REPORT = re.compile(r"The source-term budget is computed at (\d+) of (\d+) grid points")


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
def test_budget_at_points_is_as_everywhere(tmp_path, case):
    options = CASES[case]
    _deck(tmp_path / "points", everywhere=False, **options)
    _deck(tmp_path / "all", everywhere=True, **options)
    points, everywhere = _run(tmp_path / "points"), _run(tmp_path / "all")

    found = REPORT.search(points)
    assert found, "the run with point output does not say where it computes the budget"
    marked, total = map(int, found.groups())
    assert 0 < marked < total
    assert not REPORT.search(everywhere), "a BLOCK on the computational grid needs every point"

    for name in ("hs.blk", "p.tab", "c.tab", "f.blk"):
        left, right = tmp_path / "points" / name, tmp_path / "all" / name
        assert left.exists() and left.stat().st_size > 0, name
        assert left.read_bytes() == right.read_bytes(), f"{name} differs in case {case}"


def test_no_budget_without_such_output(tmp_path):
    """Without a budget quantity in the output nothing is marked or said."""
    work = tmp_path / "plain"
    _deck(work, everywhere=False)
    deck = (work / "INPUT").read_text()
    deck = re.sub(r"(?m)^TABLE 'P'.*$", "TABLE 'P' HEADER 'p.tab' XP YP HSIGN", deck)
    deck = re.sub(r"(?m)^TABLE 'C'.*$", "TABLE 'C' NOHEADER 'c.tab' HSIGN", deck)
    deck = re.sub(r"(?m)^BLOCK 'F'.*$", "BLOCK 'F' NOHEADER 'f.blk' LAYOUT 3 HSIGN", deck)
    (work / "INPUT").write_text(deck)
    assert not REPORT.search(_run(work))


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
