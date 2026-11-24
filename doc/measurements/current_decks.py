#!/usr/bin/env python3
"""Write the two decks with a current used to measure SWSIP and its neighbours.

sphys_cur  the test model examples/testmodels/sphys (so-rp physics, 50 x 20
           cells of 500 m) with a current that varies in x and y, up to
           0.8 m/s along x and 0.3 m/s along y, so that the range of
           directions of a sweep differs per frequency at most points; 15
           iterations, Hs and Tm01 on the grid and four 2D spectra.
chan_cur   the opposing case of examples/current_gradient (a channel with a
           current of up to -0.5 m/s along the waves, no source terms);
           10 iterations, Hs and RTM01 on the grid.

Both keep iterating to MXITST (NPNTS=101), so that two builds do the same
work. For the change of output on sphys_cur, run it once more with
`NUMERIC STOPC STAT MXITST=50` (its own stop) and once with `SIGIMPL
EPS2=1.E-7 NITER=100` added, as a tightly solved reference.

Usage: python3 doc/measurements/current_decks.py <directory>
Then run swan.exe in <directory>/sphys_cur and <directory>/chan_cur.
"""

from __future__ import annotations

import importlib.util
import math
import shutil
import sys
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[2]


def write_sphys_cur(directory: Path) -> None:
    source = REPOSITORY / "examples" / "testmodels" / "sphys"
    directory.mkdir(parents=True)
    for name in ("box.bot", "swaninit"):
        shutil.copy(source / name, directory / name)
    nx, ny, step = 50, 20, 500.0
    ux, uy = [], []
    for j in range(ny + 1):
        y = j * step
        ux.append(" ".join(
            f"{0.8 * math.cos(math.pi * (y - 5000.0) / 10000.0) * math.sin(2.0 * math.pi * i * step / 25000.0 + 0.6):.4f}"
            for i in range(nx + 1)))
        uy.append(" ".join(
            f"{0.3 * math.sin(2.0 * math.pi * i * step / 12500.0) * math.sin(math.pi * y / 10000.0):.4f}"
            for i in range(nx + 1)))
    (directory / "cur.dat").write_text("\n".join(ux) + "\n" + "\n".join(uy) + "\n")
    deck = (source / "INPUT").read_text()
    deck = deck.replace(
        "WIND 20.0 300.0",
        "INPGRID CURRENT REGULAR 0. 0. 0. 50 20 500. 500.\n"
        "READINP CURRENT 1.0 'cur.dat' 3 0 0 FREE\nWIND 20.0 300.0")
    deck = deck.replace("NUMERIC STOPC NPNTS=101 STAT MXITST=50 RESIDUAL 0",
                        "NUMERIC STOPC NPNTS=101 STAT MXITST=15")
    deck = deck.replace(
        "COMPUTE",
        "POINTS 'P' 5000. 5000. 12500. 2500. 20000. 7500. 24000. 5000.\n"
        "SPECOUT 'P' SPEC2D ABS 'p.sp2'\nCOMPUTE")
    if "INPGRID CURRENT" not in deck or "MXITST=15" not in deck:
        raise RuntimeError("the sphys deck has changed; adapt this script")
    (directory / "INPUT").write_text(deck)


def write_chan_cur(directory: Path) -> None:
    path = REPOSITORY / "examples" / "current_gradient" / "run.py"
    spec = importlib.util.spec_from_file_location("current_gradient_run", path)
    assert spec is not None and spec.loader is not None
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    runner.write_case(directory, -runner.SPEED, "NUMERIC STOPC NPNTS=101 STAT MXITST=10",
                      grid_output=True)


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    target = Path(sys.argv[1]).resolve()
    write_sphys_cur(target / "sphys_cur")
    write_chan_cur(target / "chan_cur")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
