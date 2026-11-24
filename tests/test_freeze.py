"""NUMERIC ... FREEZE [tol]: a stationary computation leaves a grid point out
of the next iteration when its wave height, and that of its eight
neighbours, changed by less than [tol] (relative, default 1E-4) in the last
one; every fifth iteration computes all points (SWCOMP).

It is on by default. These tests check that it changes the answer only
within the convergence error of the deck itself, that the answer does not
depend on the number of threads, and that FREEZE 0 switches it off.

Three things keep it within what a deck asks for. [tol] is never taken
larger than a hundredth of the [drel] of the stopping criterion, so a deck
with a stricter criterion gets a stricter test. With Anderson acceleration
and on a repeating grid no point is left out.

In a nonstationary computation FREEZE [tol] leaves out a grid point without
wind whose spectrum, and every spectrum its update reads, has no bin above
the level at which a spectrum would have a wave height of [tol] metres. The
decision is made in the sweep, when the point is reached, so waves that come
in from upwind in the same time step wake the point up. The tests below check
that calm points are left out, that the answer stays within [tol] of FREEZE 0
when waves enter a calm basin, when the boundary jumps and when wind starts,
and that it does not depend on the number of threads.
"""
from pathlib import Path
import os
import re
import shutil
import subprocess

import pytest

from swan_executable import swan_executable

ROOT = Path(__file__).resolve().parents[1]
SPHYS = ROOT / "examples/testmodels/sphys"


def _run(tmp_path, name, numeric, threads=2, repeating=False):
    work = tmp_path / name
    shutil.copytree(SPHYS, work)
    deck = (work / "INPUT").read_text()
    deck, count = re.subn(r"(?m)^NUMERIC .*$", numeric, deck)
    assert count == 1, "sphys has changed shape"
    if repeating:
        deck, count = re.subn(r"(?m)^COORDINATES CARTESIAN$", "COORDINATES CARTESIAN REPEATING", deck)
        assert count == 1, "sphys has changed shape"
    (work / "INPUT").write_text(deck)
    proc = subprocess.run([swan_executable()], cwd=work, capture_output=True, text=True,
                          env=dict(os.environ, OMP_NUM_THREADS=str(threads)), timeout=300)
    report = (work / "PRINT").read_text(errors="replace")
    assert proc.returncode == 0, report[-2000:]
    hs = [float(v) for v in (work / "hs.blk").read_text().split()]
    iterations = len(re.findall(r"iteration\s+\d+; sweep 1", report))
    frozen = sum(int(n) for n in re.findall(r"NUMERIC FREEZE: (\d+) grid points", report))
    return hs, iterations, frozen, (work / "hs.blk").read_bytes()


def test_freeze_stays_within_the_convergence_error(tmp_path):
    base = "NUMERIC STOPC NPNTS=101 STAT MXITST=50"
    off, it_off, frozen_off, _ = _run(tmp_path, "off", base + " FREEZE 0")
    on, it_on, frozen_on, _ = _run(tmp_path, "on", base)
    ref, _, _, _ = _run(tmp_path, "ref", "NUMERIC STOPC NPNTS=101 STAT MXITST=200 FREEZE 0")
    assert frozen_off == 0 and frozen_on > 0
    assert it_on == it_off
    gap = max(abs(a - b) for a, b in zip(on, off) if a > 0 and b > 0)
    error = max(abs(a - b) for a, b in zip(off, ref) if a > 0 and b > 0)
    #  measured on 22 November 2026: 5 mm against a convergence error of 21 mm
    assert gap <= 0.5 * error, (gap, error)


def test_freeze_does_not_depend_on_the_number_of_threads(tmp_path):
    base = "NUMERIC STOPC NPNTS=101 STAT MXITST=50"
    one = _run(tmp_path, "one", base, threads=1)[3]
    four = _run(tmp_path, "four", base, threads=4)[3]
    assert one == four


def test_freeze_follows_the_stopping_criterion_of_the_deck(tmp_path):
    """A deck that asks for [drel] = 1E-3 gets the test of FREEZE 1E-5."""
    base = "NUMERIC STOPC NPNTS=101 STAT MXITST=50"
    default = _run(tmp_path, "default", base)
    strict = _run(tmp_path, "strict", "NUMERIC STOPC DREL=1.E-3 NPNTS=101 STAT MXITST=50")
    same = _run(tmp_path, "same", base + " FREEZE 1.E-5")
    assert 0 < strict[2] < default[2]
    assert strict[3] == same[3]


def test_freeze_is_off_with_anderson_acceleration(tmp_path):
    """Anderson acceleration changes the spectrum of every point after an
    iteration, also of a point that the next iteration would leave out."""
    base = "NUMERIC STOPC NPNTS=101 STAT MXITST=30 ANDERSON 3 1.0"
    on = _run(tmp_path, "on", base)
    off = _run(tmp_path, "off", base + " FREEZE 0")
    assert "NUMERIC FREEZE" not in (tmp_path / "on" / "PRINT").read_text(errors="replace")
    assert on[3] == off[3]


def test_freeze_is_off_on_a_repeating_grid(tmp_path):
    """On a repeating grid the neighbours of a point at the edge lie at the
    other side of the grid. The run is long enough for points to settle:
    without this rule 2252 point visits were left out (23 November 2026)."""
    base = "NUMERIC STOPC NPNTS=101 STAT MXITST=120"
    on = _run(tmp_path, "on", base, repeating=True)
    off = _run(tmp_path, "off", base + " FREEZE 0", repeating=True)
    assert "NUMERIC FREEZE" not in (tmp_path / "on" / "PRINT").read_text(errors="replace")
    assert on[3] == off[3]


def _run_calm(tmp_path, name, numeric, tpar, prop="", step="1 MIN", wind=False, threads=2):
    """A 4 km basin, 20 m deep, that is calm until waves come in through its
    western boundary (TPAR file); optionally wind that starts after ten
    minutes over half of it."""
    work = tmp_path / name
    work.mkdir()
    (work / "bottom.bot").write_text("20.0 20.0\n20.0 20.0\n")
    (work / "tpar.txt").write_text(tpar)
    if wind:
        calm = "0.0 0.0\n0.0 0.0\n0.0 0.0\n0.0 0.0\n"
        storm = "15.0 15.0\n0.0 0.0\n-5.0 -5.0\n0.0 0.0\n"
        (work / "wind.wnd").write_text(calm + storm * 4)
        wind_block = ("INPGRID WIND REGULAR 0.0 0.0 0.0 1 1 4000.0 1000.0 &\n"
                      "        NONSTATIONARY 20260101.000000 10 MIN 20260101.004000\n"
                      "READINP WIND 1.0 'wind.wnd' 3 0 0 0 FREE\n")
        physics = "GEN3 KOMEN\n"
    else:
        wind_block = ""
        physics = "GEN3 KOMEN\nOFF QUAD\n"
    deck = f"""PROJECT 'CALM' '001'
SET NAUTICAL
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0.0 0.0 0.0 4000.0 1000.0 40 10 CIRCLE 24 0.05 1.0 24
INPGRID BOTTOM REGULAR 0.0 0.0 0.0 1 1 4000.0 1000.0
READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE
{wind_block}BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT FILE 'tpar.txt'
INITIAL ZERO
{physics}{prop}{numeric}
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN OUTPUT 20260101.000000 10 MIN
COMPUTE NONSTATIONARY 20260101.000000 {step} 20260101.004000
STOP
"""
    (work / "INPUT").write_text(deck)
    proc = subprocess.run([swan_executable()], cwd=work, capture_output=True, text=True,
                          env=dict(os.environ, OMP_NUM_THREADS=str(threads)), timeout=300)
    report = (work / "PRINT").read_text(errors="replace")
    assert proc.returncode == 0, report[-2000:]
    hs = [float(v) for v in (work / "hs.blk").read_text().split()]
    skipped = sum(int(n) for n in re.findall(r"NUMERIC FREEZE: (\d+) updates", report))
    return hs, skipped, (work / "hs.blk").read_bytes()


# waves of 1 m come in after 10 minutes of calm
ENTER = ("TPAR\n20260101.000000 0.0 6.0 270.0 20.0\n20260101.001000 0.0 6.0 270.0 20.0\n"
         "20260101.001200 1.0 6.0 250.0 20.0\n20260101.004000 1.0 6.0 250.0 20.0\n")
# the boundary jumps from 1 to 2 m after 20 minutes
JUMP = ("TPAR\n20260101.000000 1.0 6.0 270.0 20.0\n20260101.002000 1.0 6.0 270.0 20.0\n"
        "20260101.002200 2.0 6.0 240.0 20.0\n20260101.004000 2.0 6.0 240.0 20.0\n")
ON = "NUMERIC STOPC NONSTAT MXITNS=1"
OFF = "NUMERIC STOPC NONSTAT MXITNS=1 FREEZE 0"


def _largest_gap(a, b):
    return max(abs(x - y) for x, y in zip(a, b) if x >= 0 and y >= 0)


def test_calm_points_are_left_out_of_a_nonstationary_run(tmp_path):
    """Points ahead of the waves entering the basin are left out; the answer
    stays within [tol] and does not depend on the number of threads."""
    off, off_skipped, _ = _run_calm(tmp_path, "off", OFF, ENTER)
    on2, on2_skipped, on2_bytes = _run_calm(tmp_path, "on2", ON, ENTER, threads=2)
    _, _, on1_bytes = _run_calm(tmp_path, "on1", ON, ENTER, threads=1)
    assert off_skipped == 0
    assert on2_skipped > 0
    assert on1_bytes == on2_bytes
    assert _largest_gap(on2, off) <= 1.E-4


def test_a_boundary_jump_reaches_the_calm_points(tmp_path):
    """With BSBT and steps of 2 minutes the long waves cross more than ten
    cells per step; waves entering the calm basin and a jump of the boundary
    must still reach every point within the step."""
    for name, tpar in (("enter", ENTER), ("jump", JUMP)):
        off, _, _ = _run_calm(tmp_path, name + "_off", OFF, tpar, prop="PROP BSBT\n", step="2 MIN")
        on, _, _ = _run_calm(tmp_path, name + "_on", ON, tpar, prop="PROP BSBT\n", step="2 MIN")
        assert _largest_gap(on, off) <= 1.E-4, name


def test_wind_wakes_calm_points(tmp_path):
    """Wind that starts over a calm basin makes its points count: fewer
    points are left out than without wind, and the answer stays within [tol]."""
    _, calm_skipped, _ = _run_calm(tmp_path, "calm", ON, ENTER)
    off, _, _ = _run_calm(tmp_path, "off", OFF, ENTER, wind=True)
    on, wind_skipped, _ = _run_calm(tmp_path, "on", ON, ENTER, wind=True)
    assert 0 < wind_skipped < calm_skipped
    assert _largest_gap(on, off) <= 1.E-4
