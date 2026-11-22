"""NUMERIC ... COARSE [factor]: a stationary computation on a structured grid
first solves the same problem on every [factor]-th grid line and takes that
solution as its first guess (src/swan_coarse_init.f90).

A first guess may change how fast the iteration gets to its answer, not the
answer. So next to "it takes fewer iterations" these tests check that the
answer stays the same where the coarse grid does not resolve the domain: a
pond, a thin wall between two coarse lines, an obstacle.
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
VOORDELTA = ROOT / "examples/voordelta"
QUICK = ROOT / "examples/quick_test"
NONSTAT = ROOT / "examples/nonstationary/regular"

ON_FULL_GRID = "NUMERIC COARSE: computation on the full grid"
#  the so-rp numerics, with the stopping test that does not stop too early
SPHYS_NUMERIC = "NUMERIC STOPC DREL=0.01 CURVAT=0.001 NPNTS=98 STAT MXITST=400 ALFA=0.01 EXTRAP 10"


def _swan(work, threads=2, timeout=300):
    proc = subprocess.run([swan_executable()], cwd=work, capture_output=True, text=True,
                          env=dict(os.environ, OMP_NUM_THREADS=str(threads)), timeout=timeout)
    return proc, (work / "PRINT").read_text(errors="replace")


def _iterations(report):
    """Iterations on the coarse grid and on the full grid."""
    count = lambda text: max(map(int, re.findall(r"iteration\s+(\d+);", text)), default=0)
    parts = report.split(ON_FULL_GRID)
    return (count(parts[0]), count(parts[1])) if len(parts) == 2 else (0, count(report))


def _hs(path):
    return [float(value) for value in path.read_text().split()]


def _filled(report):
    """Grid points that took the coarse solution, and wet grid points."""
    found = re.search(r"replaces the first guess in\s+(\d+)\s+of\s+(\d+) wet grid points", report)
    assert found, report[-2000:]
    return int(found.group(1)), int(found.group(2))


def _run_sphys(tmp_path, name, numeric, threads=2):
    work = tmp_path / name
    shutil.copytree(SPHYS, work)
    deck = (work / "INPUT").read_text()
    deck, count = re.subn(r"(?m)^NUMERIC .*$", numeric, deck)
    assert count == 1, "sphys has changed shape"
    (work / "INPUT").write_text(deck)
    proc, report = _swan(work, threads)
    assert proc.returncode == 0, report[-2000:]
    return report, (work / "hs.blk").read_bytes()


def test_the_same_answer_in_fewer_iterations(tmp_path):
    plain, plain_bytes = _run_sphys(tmp_path, "plain", SPHYS_NUMERIC)
    assert "NUMERIC COARSE" not in plain
    assert _iterations(plain) == (0, 100), "sphys no longer stops where this test expects"

    coarse, coarse_bytes = _run_sphys(tmp_path, "coarse", SPHYS_NUMERIC + " COARSE 2")
    assert "NUMERIC COARSE: computation on a grid that is 2 times as coarse (26 x 11 lines" in coarse
    #  every point that is not on the edge of this grid without land
    assert _filled(coarse) == (49 * 19, 51 * 21)
    on_coarse, on_full = _iterations(coarse)
    assert on_coarse > 0
    assert on_full <= 80, f"{on_full} iterations on the full grid, against 100 without COARSE"

    #  both runs stop within a millimetre of a run of 600 iterations
    #  (scripts/stop_check.py), so they must agree with each other
    differences = [abs(a - b) for a, b in zip(_hs(tmp_path / "plain/hs.blk"), _hs(tmp_path / "coarse/hs.blk"))]
    assert len(differences) == 51 * 21
    assert max(differences) <= 0.003

    _, one_thread = _run_sphys(tmp_path, "coarse1", SPHYS_NUMERIC + " COARSE 2", threads=1)
    _, four_threads = _run_sphys(tmp_path, "coarse4", SPHYS_NUMERIC + " COARSE 2", threads=4)
    assert one_thread == coarse_bytes == four_threads, "the output depends on the number of threads"


def _run_voordelta(tmp_path, name, numeric):
    work = tmp_path / name
    work.mkdir()
    shutil.copy(VOORDELTA / "voordelta.dep", work)
    deck = (VOORDELTA / "voordelta.swn").read_text()
    assert "\nCOMPUTE\n" in deck and "NUMERIC" not in deck, "voordelta has changed shape"
    (work / "INPUT").write_text(deck.replace("\nCOMPUTE\n", f"\n{numeric}\nCOMPUTE\n", 1))
    proc, report = _swan(work, threads=4)
    assert proc.returncode == 0, report[-2000:]
    return report, _hs(work / "voordelta_hs.blk")


def test_what_the_coarse_grid_does_not_resolve_keeps_its_first_guess(tmp_path):
    """Voordelta has ponds and channels of a few grid points, and shoals that
    a coarse grid does not see.

    A pond has its waves from the first guess alone: without linear growth a
    spectrum of zero stays zero. An earlier version filled such points from
    the nearest coarse points; a pond of seven points (around ix=56, iy=35)
    then stayed at Hs = 0 where the plain run has 0.32 m, also after 400
    iterations. Behind a shoal between two coarse lines the coarse solution
    is too high. Without the lowering by the ratio of the two first guesses,
    COARSE 2 stops with Hs 0.21 m too high at ix=79, iy=112."""
    _, plain = _run_voordelta(tmp_path, "plain", "$")
    for factor in (2, 4):
        report, coarse = _run_voordelta(tmp_path, f"coarse{factor}", f"NUMERIC COARSE {factor}")
        filled, wet = _filled(report)
        assert wet == 9072
        assert 0.4 * wet < filled < 0.7 * wet, "the coast and the channels must be left out"

        pairs = [(a, b) for a, b in zip(plain, coarse) if a > -1 or b > -1]
        assert len(pairs) == wet
        emptied = [(a, b) for a, b in pairs if a > 0.05 and b < 0.5 * a]
        assert not emptied, f"{len(emptied)} points lost their waves, the first: {emptied[0]}"
        differences = [abs(a - b) for a, b in pairs]
        #  both runs stop at the default criterion of SWAN, up to 4 cm from a
        #  run of 400 iterations at single points, so they differ that much
        assert max(differences) < 0.08, f"COARSE {factor}"
        assert sum(differences) / len(differences) < 0.01, f"COARSE {factor}"


POND_DECK = """PROJECT 'POND' '001'
$ 40 x 20 cells of 250 m, 15 m deep. Land lies right across the grid, with a
$ pond of 3 x 3 points in it. Behind it stand a wall of land one point wide
$ and a short obstacle, both between two coarse grid lines.
SET LEVEL 0.0 NAUTICAL
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0. 0. 0. 10000.0 5000.0 40 20 CIRCLE 36 0.04 1.0 24
INPGRID BOTTOM REGULAR 0. 0. 0. 40 20 250.0 250.0 EXCEPTION -99.0
READINP BOTTOM 1.0 'pond.bot' 1 0 FREE
WIND 15.0 270.0
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 2.0 7.5 270.0 25.0
GEN3 KOMEN
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
OBSTACLE TRANS 0.3 LINE 8625. 375. 8625. 1125.
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN
{numeric}
COMPUTE
STOP
"""


def _pond_bottom():
    rows = []
    for iy in range(21):
        row = []
        for ix in range(41):
            depth = 15.0
            if 4 <= ix <= 24:
                depth = 4.0 if 14 <= ix <= 16 and 9 <= iy <= 11 else -99.0
            if ix == 30 and 4 <= iy <= 16:
                depth = -99.0
            row.append(f"{depth:.2f}")
        rows.append(" ".join(row))
    return "\n".join(rows) + "\n"


def _run_pond(tmp_path, name, numeric):
    work = tmp_path / name
    work.mkdir()
    (work / "pond.bot").write_text(_pond_bottom())
    (work / "INPUT").write_text(POND_DECK.format(numeric=numeric))
    proc, report = _swan(work)
    assert proc.returncode == 0, report[-2000:]
    return report, _hs(work / "hs.blk")


@pytest.mark.parametrize("factor", [3, 4])
def test_long_runs_end_at_the_same_answer(tmp_path, factor):
    """With 40 meshes, a factor of 3 leaves a last coarse mesh of one cell."""
    forced = "NUMERIC STOPC NPNTS=101 STAT MXITST=60"
    _, plain = _run_pond(tmp_path, "plain", forced)
    report, coarse = _run_pond(tmp_path, "coarse", f"{forced} COARSE {factor}")
    filled, wet = _filled(report)
    assert wet == 416
    assert 0 < filled < wet

    pond = 10 * 41 + 15  # the middle of the pond, the only point of it with four neighbours
    assert plain[pond] > 0.2
    assert abs(coarse[pond] - plain[pond]) < 0.002

    differences = [abs(a - b) for a, b in zip(plain, coarse) if a > -1 or b > -1]
    assert len(differences) == wet
    #  two plain runs of 60 and 120 iterations differ by 1 mm at most
    assert max(differences) < 0.015
    assert sum(differences) / len(differences) < 0.002


def _quick_test(tmp_path, numeric, second_compute=False):
    work = tmp_path / "work"
    work.mkdir()
    shutil.copy(QUICK / "bottom.bot", work)
    deck = (QUICK / "quick_test.swn").read_text()
    assert "\nCOMPUTE\n" in deck, "quick_test has changed shape"
    commands = f"\n{numeric}\nCOMPUTE\n" + ("COMPUTE\n" if second_compute else "")
    (work / "INPUT").write_text(deck.replace("\nCOMPUTE\n", commands, 1))
    return _swan(work, timeout=60)


@pytest.mark.parametrize("value", ["1", "2.5", "-2"])
def test_wrong_factor_is_refused(tmp_path, value):
    proc, report = _quick_test(tmp_path, f"NUMERIC STOPC STAT MXITST=30 COARSE {value}")
    assert proc.returncode != 0
    assert "[factor] of NUMERIC COARSE must be a whole number of at least 2" in report


def test_second_compute_starts_from_the_first(tmp_path):
    proc, report = _quick_test(tmp_path, "NUMERIC COARSE 2", second_compute=True)
    assert proc.returncode == 0, report[-2000:]
    assert report.count(ON_FULL_GRID) == 1
    assert report.count("NUMERIC COARSE is not used when the computation starts from an earlier solution; ignored") == 1


def test_nonstationary_run_ignores_the_option_with_a_warning(tmp_path):
    work = tmp_path / "nonstat"
    shutil.copytree(NONSTAT, work)
    deck = next(work.glob("*.swn")).read_text()
    assert "\nCOMPUTE" in deck
    (work / "INPUT").write_text(deck.replace("\nCOMPUTE", "\nNUMERIC COARSE 2\nCOMPUTE", 1))
    proc, report = _swan(work, timeout=60)
    assert proc.returncode == 0, report[-2000:]
    #  once, not at every time step
    assert report.count("NUMERIC COARSE applies to stationary computations only; ignored") == 1
    assert ON_FULL_GRID not in report
