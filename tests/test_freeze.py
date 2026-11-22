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
