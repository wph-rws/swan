"""Dry points next to wet ones: a shoal that falls dry.

A shoal falls dry during a nonstationary run. Upstream decides from the
depth of the previous time step whether a point has land in its stencil,
but takes the refraction from the new depth, where the shoal has the wave
number -1. The points next to the shoal then turned up to 39 degrees in
the step in which it fell dry. No example deck reaches this.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

from swan_executable import swan_executable

REPO = Path(__file__).resolve().parent.parent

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
