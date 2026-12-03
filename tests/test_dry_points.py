"""Dry points next to wet ones: a shoal that falls dry and a cut-off basin.

Two small decks, each for a fault that upstream has and that no example
deck reaches.

- A shoal falls dry during a nonstationary run. Upstream decides from the
  depth of the previous time step whether a point has land in its stencil,
  but takes the refraction from the new depth, where the shoal has the wave
  number -1. The points next to the shoal then turned up to 39 degrees in
  the step in which it fell dry.
- A lagoon lies behind a dry ridge. The set-up is known up to a constant in
  every wet basin on its own; upstream fixes the constant of the basin with
  the deepest point and gives the other basins the same correction. The
  lagoon has no waves, so its set-up must be zero; it got the 3 mm that
  belong to the sea.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from swan_executable import swan_executable

REPO = Path(__file__).resolve().parent.parent
SETUP2D = REPO / "examples" / "setup" / "setup2d.swn"


def _run(work: Path, deck: str, files: dict[str, str], threads: int = 1) -> None:
    work.mkdir(parents=True)
    (work / "INPUT").write_text(deck, encoding="utf-8")
    for name, text in files.items():
        (work / name).write_text(text, encoding="utf-8")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    result = subprocess.run([swan_executable()], cwd=work, env=env,
                            capture_output=True, text=True, timeout=120)
    report = (work / "PRINT").read_text(errors="replace")
    assert result.returncode == 0, report[-3000:]
    assert (work / "norm_end").exists(), report[-3000:]


def _table(path: Path, skip: int = 0) -> list[list[float]]:
    rows = [line.split()[skip:] for line in path.read_text().splitlines() if line.strip()]
    return [[float(value) for value in row] for row in rows]


# A flat bottom of 2 m with a shoal of 3 x 3 points in the middle. The water
# level is 0 m for two steps and -0.5 m after that.
SHOAL_DECK = """PROJECT 'SHOAL' '001'
SET NAUTICAL
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0.0 0.0 0.0 2000.0 1000.0 20 10 CIRCLE 36 0.05 1.0 20
INPGRID BOTTOM REGULAR 0.0 0.0 0.0 20 10 100.0 100.0
READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE
INPGRID WLEV REGULAR 0.0 0.0 0.0 1 1 2000.0 1000.0 &
        NONSTATIONARY 20260101.000000 2 MIN 20260101.000800
READINP WLEV 1.0 'wlev.dat' 3 0 FREE
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 0.5 6.0 250.0 20.0
INITIAL PAR 0.5 6.0 250.0 20.0
GEN3 KOMEN
PROP BSBT
OFF QUAD
OFF WCAP
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
POINTS 'P' 800.0 500.0 1000.0 300.0 1000.0 700.0 1200.0 500.0 1200.0 300.0
TABLE 'P' NOHEADER 'p.tbl' TIME DIR OUTPUT 20260101.000000 2 MIN
COMPUTE NONSTATIONARY 20260101.000000 2 MIN 20260101.000800
STOP
"""


def _shoal_bottom(depth: float) -> str:
    rows = []
    for j in range(11):
        rows.append(" ".join(
            f"{depth if 9 <= i <= 11 and 4 <= j <= 6 else 2.0:.2f}" for i in range(21)))
    return "\n".join(rows) + "\n"


def test_refraction_next_to_a_point_that_falls_dry(tmp_path):
    levels = "".join(f"{v} {v}\n{v} {v}\n" for v in ("0.0", "0.0", "-0.5", "-0.5", "-0.5"))
    directions = {}
    #  A shoal of 0.3 m falls dry in the third step; one of -0.2 m is dry
    #  from the start, so that its neighbours never refract on it.
    for name, depth in (("falls_dry", 0.3), ("always_dry", -0.2)):
        work = tmp_path / name
        _run(work, SHOAL_DECK, {"bottom.bot": _shoal_bottom(depth), "wlev.dat": levels})
        rows = _table(work / "p.tbl", skip=1)
        assert len(rows) == 25, "five points at five times"
        directions[name] = [row[0] for row in rows[10:15]]  # the step of 00:04
    turn = max(abs(a - b) for a, b in zip(directions["falls_dry"], directions["always_dry"]))
    #  Upstream 43e9bbb and the fork before this fix: 39 degrees. With the
    #  fix 5 degrees remain, from the energy the shoal still passed on.
    assert turn < 10.0, directions


def _ridge_bottom() -> str:
    #  41 x 21 points of 50 m: a sea from 10 m to 0.5 m, a ridge 1 m above the
    #  water in columns 28 to 30, and behind it a lagoon of 2 m with one
    #  point of 3 m.
    rows = []
    for j in range(21):
        row = []
        for i in range(41):
            if i < 28:
                depth = 10.0 - 9.5 * i / 27.0
            elif i <= 30:
                depth = -1.0
            else:
                depth = 2.0
            if (i, j) == (36, 10):
                depth = 3.0
            row.append(f"{depth:.3f}")
        rows.append(" ".join(row))
    return "\n".join(rows) + "\n"


def _ridge_deck() -> str:
    deck = SETUP2D.read_text(encoding="utf-8")
    for old, new in [
        ("'slope.bot'", "'ridge.bot'"),
        ("WIND 10.0 250.0", ""),
        ("GEN3 KOMEN", "GEN3 KOMEN\nOFF QUAD"),
        ("POINTS 'LINE' 1000. 500. 1500. 500. 1800. 500. 1900. 300.",
         "POINTS 'LINE' 0. 500. 1000. 500. 1800. 500. 1700. 200."),
        ("TABLE 'LINE' HEADER 'setup2d.tbl' XP YP DEPTH HSIGN SETUP TM01 DIR",
         "TABLE 'LINE' NOHEADER 'setup.tbl' HSIGN SETUP"),
    ]:
        assert old in deck, "the set-up example has changed shape"
        deck = deck.replace(old, new, 1)
    return deck


@pytest.mark.parametrize("threads", [1, 4])
def test_cut_off_basin_gets_its_own_setup_level(tmp_path, threads):
    work = tmp_path / "ridge"
    _run(work, _ridge_deck(), {"ridge.bot": _ridge_bottom()}, threads=threads)
    sea_edge, sea, lagoon, lagoon_south = _table(work / "setup.tbl")
    assert sea[0] > 1.0, "the waves reach the middle of the sea"
    assert abs(sea[1] + 6.037e-3) < 2.0e-5, "the set-down in the sea has changed"
    assert abs(sea_edge[1] - 3.236e-3) < 2.0e-5, "the set-up at the sea boundary has changed"
    #  No waves pass the ridge, so nothing sets the lagoon up or down.
    #  Upstream 43e9bbb gives 3.2 mm here, the fork before this fix 2.7 mm.
    assert lagoon[0] == 0.0 and lagoon_south[0] == 0.0
    assert abs(lagoon[1]) < 1.0e-5 and abs(lagoon_south[1]) < 1.0e-5
