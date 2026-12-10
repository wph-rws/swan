#!/usr/bin/env python3
"""Write the decks of the speed suite, one directory per deck.

Every deck of the suite is made here from files in the repository: the
Voordelta example (examples/voordelta), the data files of the nonstationary
Voordelta decks in benchmarks/windows/decks, and the mesh generator of
examples/voordelta_unstructured. Each deck takes one route through SWAN, so
that its time is mostly that route; benchmarks/speed-test-plan.md gives the
routes and the commits that changed them.

    python3 benchmarks/speed_decks.py OUTDIR            # all decks
    python3 benchmarks/speed_decks.py OUTDIR --decks s_komen,n_sl
    python3 benchmarks/speed_decks.py --list

Besides the deck directories, OUTDIR gets manifest.json, which
benchmarks/windows/speed_suite.ps1 reads: per deck its route, the commits
that changed that route, the output files to compare, and whether upstream
SWAN can run it (a deck that uses a command only the fork knows cannot).
Every deck writes its significant wave height to hs.blk, and most also a
table sites.tbl at three points.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import random
import shutil
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
VOORDELTA = REPO / "examples" / "voordelta"
NONSTAT = REPO / "benchmarks" / "windows" / "decks"
UNSTRUC = REPO / "examples" / "voordelta_unstructured"


@dataclass
class Deck:
    name: str
    route: int
    what: str
    commits: list[str]
    upstream: bool = True
    blocks: list[str] = field(default_factory=lambda: ["hs.blk"])
    table: str = "sites.tbl"
    #  the deck it is set against when a route is an option of the fork
    #  (on against off), or None
    pair: str | None = None


# ---------------------------------------------------------------- stationary

GRID = """CGRID REGULAR 20000.0 380000.0 0.0 65000.0 70000.0 130 140 &
      CIRCLE 36 0.04 1.0 24
INPGRID BOTTOM REGULAR 20000.0 380000.0 0.0 260 280 250.0 250.0 &
        EXCEPTION -999.0
READINP BOTTOM 1.0 'voordelta.dep' 3 0 FREE"""

FORCING = """WIND 15.0 270.0
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 2.0 7.5 270.0 25.0"""

PHYSICS = """GEN3 KOMEN
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038"""

SITES = "POINTS 'SITES' 30000.0 430000.0 45000.0 420000.0 55000.0 440000.0"

OBSTACLES = """OBSTACLE TRANSM 0.5 REFL 0.0 LINE 35000. 405000. 55000. 405000.
OBSTACLE TRANSM 0.5 REFL 0.0 LINE 35000. 420000. 55000. 420000.
OBSTACLE TRANSM 0.5 REFL 0.0 LINE 35000. 435000. 55000. 435000."""

CURRENT = """INPGRID CURRENT REGULAR 20000.0 380000.0 0.0 1 1 65000.0 70000.0
READINP CURRENT 1.0 'cur.dat' 1 0 FREE"""

WLEVEL = """INPGRID WLEVEL REGULAR 20000.0 380000.0 0.0 1 1 65000.0 70000.0 &
        NONSTATIONARY 20260101.000000 5 MIN 20260101.001500
READINP WLEVEL 1.0 'wlev.dat' 1 0 FREE"""

#  A stop that a run reaches, so that an option that saves iterations can
#  show it; with NPNTS=101 every run makes all its iterations.
STOPC_STAT = "NUMERIC STOPC NPNTS=99.5 STAT MXITST=100"


def stationary(physics: str = PHYSICS, extra: str = "", numeric: str = "",
               project: str = "SUITE") -> str:
    return f"""$ Speed suite: Voordelta, 131 x 141 points, 36 directions, 25 frequencies,
$ stationary. Written by benchmarks/speed_decks.py.
PROJECT '{project}' '001'
SET LEVEL 0.0 NAUTICAL
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
{GRID}
{extra}
{FORCING}
{physics}
{numeric}
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN
{SITES}
TABLE 'SITES' HEADER 'sites.tbl' XP YP DEPTH HSIGN TM01 DIR
COMPUTE
STOP
"""


def spherical(mode: str) -> str:
    """Voordelta's bottom on a grid of longitude and latitude.

    65 km by 70 km at 51.7 degrees north is about 0.942 by 0.630 degrees; the
    250 m bottom cells become 0.003623 by 0.002248 degrees. The forcing is
    that of the Cartesian deck, so the route differs only in the coordinates.
    """
    nonstat = mode == "nonstationary"
    compute = ("COMPUTE NONSTATIONARY 20260101.000000 1 MIN 20260101.003000"
               if nonstat else "COMPUTE")
    output = " OUTPUT 20260101.000000 10 MIN" if nonstat else ""
    tabout = " OUTPUT 20260101.000000 10 MIN" if nonstat else ""
    return f"""$ Speed suite: Voordelta's bottom on a spherical grid, {mode}.
$ Written by benchmarks/speed_decks.py.
PROJECT 'SUITESPH' '001'
SET LEVEL 0.0 NAUTICAL
MODE {"NONSTATIONARY" if nonstat else "STATIONARY"} TWODIMENSIONAL
COORDINATES SPHERICAL
CGRID REGULAR 3.0 51.4 0.0 0.942 0.630 130 140 &
      CIRCLE 36 0.04 1.0 24
INPGRID BOTTOM REGULAR 3.0 51.4 0.0 260 280 0.003623 0.002248 &
        EXCEPTION -999.0
READINP BOTTOM 1.0 'voordelta.dep' 3 0 FREE
{FORCING}
{PHYSICS}
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN{output}
POINTS 'SITES' 3.145 51.850 3.362 51.760 3.507 51.940
TABLE 'SITES' HEADER 'sites.tbl' XP YP DEPTH HSIGN TM01 DIR{tabout}
{compute}
STOP
"""


# ------------------------------------------------------------- nonstationary

def nonstationary(extra: str = "", physics: str = PHYSICS, numeric: str = "",
                  output: str = "", wind: bool = True, minutes: int = 30,
                  every: int = 10) -> str:
    """Voordelta run nonstationary, as benchmarks/windows/decks/voordelta_nonstat.

    S&L is the default scheme of a nonstationary run; a deck that wants BSBT
    says PROP BSBT in [extra].
    """
    forcing = FORCING if wind else "\n".join(FORCING.splitlines()[1:])
    end = f"20260101.{minutes // 60:02d}{minutes % 60:02d}00"
    return f"""$ Speed suite: Voordelta, 131 x 141 points, 36 directions, 25 frequencies,
$ nonstationary, {minutes} steps of 1 minute. Written by benchmarks/speed_decks.py.
PROJECT 'SUITEN' '001'
SET LEVEL 0.0 NAUTICAL
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
{GRID}
{extra}
{forcing}
{physics}
{numeric}
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN OUTPUT 20260101.000000 {every} MIN
{SITES}
TABLE 'SITES' HEADER 'sites.tbl' TIME XP YP DEPTH HSIGN TM01 DIR &
      OUTPUT 20260101.000000 {every} MIN
{output}
COMPUTE NONSTATIONARY 20260101.000000 1 MIN {end}
STOP
"""


STOPC_NONSTAT = ("NUMERIC STOPC DABS=0.005 DREL=0.01 CURVAT=0.005 NPNTS=101 "
                 "NONSTAT MXITNS=5")

OUTPUT_BLOCK = """BLOCK 'COMPGRID' NOHEADER 'fields.blk' LAYOUT 3 HSIGN TM01 TM02 DIR &
      DSPR RTP TPS WLEN STEEPNESS UBOT TRANSP FORCE OUTPUT 20260101.000000 3 MIN"""

OUTPUT_PARTITIONS = """BLOCK 'COMPGRID' NOHEADER 'parts.blk' LAYOUT 3 PTHSIGN PTRTP PTDIR &
      PTDSPR PTWLEN PTSTEEPNESS OUTPUT 20260101.000000 3 MIN"""

OUTPUT_POINTS = """POINTS 'MANY' FILE 'points.loc'
TABLE 'MANY' NOHEADER 'many.tbl' HSIGN TM01 DIR OUTPUT 20260101.000000 3 MIN"""


# --------------------------------------------------------------- curvilinear

CURV_MXC = 101
CURV_MYC = 111

CURV_GRID = f"""CGRID CURVILINEAR {CURV_MXC - 1} {CURV_MYC - 1} EXCEPTION 0.0 0.0 &
      CIRCLE 36 0.04 1.0 24
READGRID COORD 1.0 'curv.grd' 3 0 0 FREE
INPGRID BOTTOM REGULAR 20000.0 380000.0 0.0 260 280 250.0 250.0 &
        EXCEPTION -999.0
READINP BOTTOM 1.0 'voordelta.dep' 3 0 FREE"""

CURV_FORCING = f"""WIND 15.0 270.0
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SEGMENT IJ 0 5 0 {CURV_MYC - 1} CONSTANT PAR 2.0 7.5 270.0 25.0"""


def curvilinear_stationary(physics: str = PHYSICS, extra: str = "", numeric: str = "",
                           output: str = "", project: str = "SUITEC") -> str:
    return f"""$ Speed suite: curved Voordelta grid, {CURV_MXC} x {CURV_MYC} points,
$ 36 directions, 25 frequencies, stationary. Written by benchmarks/speed_decks.py.
PROJECT '{project}' '001'
SET LEVEL 0.0 NAUTICAL
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
{CURV_GRID}
{extra}
{CURV_FORCING}
{physics}
{numeric}
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN
{SITES}
TABLE 'SITES' HEADER 'sites.tbl' XP YP DEPTH HSIGN TM01 DIR
{output}
COMPUTE
STOP
"""


def curvilinear_nonstationary(extra: str = "", physics: str = PHYSICS, numeric: str = "",
                              output: str = "", minutes: int = 15, every: int = 5) -> str:
    end = f"20260101.{minutes // 60:02d}{minutes % 60:02d}00"
    return f"""$ Speed suite: curved Voordelta grid, {CURV_MXC} x {CURV_MYC} points,
$ nonstationary, {minutes} steps of 1 minute. Written by benchmarks/speed_decks.py.
PROJECT 'SUITECN' '001'
SET LEVEL 0.0 NAUTICAL
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
{CURV_GRID}
{extra}
{CURV_FORCING}
{physics}
{numeric}
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN OUTPUT 20260101.000000 {every} MIN
{SITES}
TABLE 'SITES' HEADER 'sites.tbl' XP YP DEPTH HSIGN TM01 DIR OUTPUT 20260101.000000 {every} MIN
{output}
COMPUTE NONSTATIONARY 20260101.000000 1 MIN {end}
STOP
"""


# -------------------------------------------------------------- unstructured

def unstructured(mesh: str, mode: str) -> str:
    nonstat = mode == "nonstationary"
    output = " OUTPUT 20260101.000000 5 MIN" if nonstat else ""
    compute = ("COMPUTE NONSTATIONARY 20260101.000000 1 MIN 20260101.001000"
               if nonstat else "COMPUTE")
    return f"""$ Speed suite: Voordelta on a triangular mesh ({mesh}), {mode}.
$ Written by benchmarks/speed_decks.py.
PROJECT 'SUITEU' '001'
SET LEVEL 0.0 NAUTICAL
MODE {"NONSTATIONARY" if nonstat else "STATIONARY"} TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID UNSTRUCTURED CIRCLE 36 0.04 1.0 24
READGRID UNSTRUCTURED TRIANGLE 'voordelta_unstructured'
INPGRID BOTTOM REGULAR 20000.0 380000.0 0.0 260 280 250.0 250.0 &
        EXCEPTION -999.0
READINP BOTTOM 1.0 'voordelta.dep' 3 0 FREE
WIND 15.0 270.0
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE 1 CONSTANT PAR 2.0 7.5 270.0 25.0
{PHYSICS}
FRAME 'MAP' 20000.0 380000.0 0.0 65000.0 70000.0 130 140
BLOCK 'MAP' NOHEADER 'hs.blk' LAYOUT 3 HSIGN{output}
{SITES}
TABLE 'SITES' HEADER 'sites.tbl' XP YP DEPTH HSIGN TM01 DIR{output}
{compute}
STOP
"""


# ------------------------------------------------------------------ the suite

DECKS: list[tuple[Deck, callable]] = []


def deck(name, route, what, commits, text, data=(), **kw):
    DECKS.append((Deck(name, route, what, list(commits), **kw), (text, tuple(data))))


#  stationary, structured
deck("s_komen", 15, "stationary core: sweep, DIA, Komen, the sweep cache",
     ["beeafae", "eac0131", "d596a10", "c04cb8d", "f83ab3a"], stationary())
deck("s_westhuysen", 20, "GEN3 WESTHUYSEN, the default physics of 41.51",
     ["1d6976d"], stationary(PHYSICS.replace("GEN3 KOMEN", "GEN3 WESTHUYSEN")))
deck("s_janssen", 20, "GEN3 JANSSEN wind input (SWIND4)",
     ["1d6976d"], stationary(PHYSICS.replace("GEN3 KOMEN", "GEN3 JANSSEN")))
deck("s_swelldrag", 20, "GEN3 WESTHUYSEN DRAG SWELL (WINDP1, IDRAG=3)",
     ["1d6976d"], stationary(PHYSICS.replace("GEN3 KOMEN", "GEN3 WESTHUYSEN DRAG SWELL")))
deck("s_st6", 17, "GEN3 ST6 on the Voordelta grid",
     ["eac0131", "d1db809"],
     stationary(PHYSICS.replace(
         "GEN3 KOMEN", "GEN3 ST6 4.7E-7 6.6E-6 4.0 4.0 UP HWANG VECTAU U10PROXY 28.0 AGROW\n"
         "SSWELL ZIEGER")))
deck("s_current", 9, "stationary with a current; the sweep cache is not used",
     ["70e397a", "22fedc8"], stationary(extra=CURRENT), data=["cur.dat"])
deck("s_obstacles", 15, "stationary with three obstacles; obstacle points leave the cache",
     ["f83ab3a", "22bc76d"], stationary(extra=OBSTACLES))
deck("s_setup", 21, "wave-induced set-up (SETUPP, SETUP2D)",
     ["6cfde02"],
     stationary(physics=PHYSICS + "\nSETUP", numeric="NUMERIC SETUP 1.E-6 3 1000\n"
                "NUMERIC ACCUR 0.005 0.005 0.005 99.5 40"))
deck("s_spherical", 5, "spherical coordinates, stationary",
     ["52270ec"], spherical("stationary"))
deck("s_triad_spb", 12, "TRIAD SPB", ["52270ec"],
     stationary(PHYSICS.replace("GEN3 KOMEN", "GEN3 WESTHUYSEN") + "\nTRIAD SPB"))
deck("s_quad3_ftim", 12, "QUADRUPLET 3 and TRIAD FTIM (SWSNL3, SWFTIM)", ["52270ec"],
     stationary(PHYSICS.replace("GEN3 KOMEN", "GEN3 WESTHUYSEN") + "\nQUADRUPLET 3\nTRIAD FTIM"))
deck("s_mdia", 12, "QUADRUPLET 4, MDIA (SWSNL4)", ["52270ec"],
     stationary(PHYSICS.replace("GEN3 KOMEN", "GEN3 WESTHUYSEN") + "\nQUADRUPLET 4\n"
                "MDIA LAMBDA 0.20 0.25 0.30 CNL4 0.66 0.66 0.66"),
     #  upstream 43e9bbb (OpenMP, -O3) aborts on this deck with more than one
     #  thread, and runs it on one (1 December 2026); not yet looked into
     upstream=False)
deck("s_fric_madsen", 12, "FRICTION MADSEN", ["52270ec"],
     stationary(PHYSICS.replace("FRICTION JONSWAP CONSTANT 0.038", "FRICTION MADSEN 0.05")))
deck("s_fric_ripples", 12, "FRICTION RIPPLES", ["52270ec"],
     stationary(PHYSICS.replace("FRICTION JONSWAP CONSTANT 0.038", "FRICTION RIPPLES 2.65 0.0001")))
deck("s_diffraction", 12, "DIFFRACTION (DIFPAR)", ["52270ec"],
     stationary(extra="DIFFRACTION"))
#  options of the fork, on against off
deck("s_stopc", 14, "NUMERIC STOPC to 99.5% of the points (the plain run of the options)",
     ["d596a10"], stationary(numeric=STOPC_STAT))
deck("s_stopc_freeze0", 14, "as s_stopc with FREEZE 0 (settled points not left out)",
     ["d596a10"], stationary(numeric=STOPC_STAT + " FREEZE 0"), upstream=False, pair="s_stopc")
deck("s_anderson", 14, "as s_stopc with Anderson acceleration",
     ["d3c9260"], stationary(numeric=STOPC_STAT + " ANDERSON 3 1.0"), upstream=False, pair="s_stopc")
deck("s_coarse", 14, "as s_stopc with a start on a grid twice as coarse",
     ["ceb9d7a"], stationary(numeric=STOPC_STAT + " COARSE 2"), upstream=False, pair="s_stopc")

#  nonstationary, structured
deck("n_sl", 3, "nonstationary S&L, no current: the tile queue of the sweep",
     ["beeafae", "22bc76d", "36d71f7"], nonstationary())
deck("n_sl_current", 10, "nonstationary S&L with a current",
     ["22fedc8", "70e397a", "36d71f7"], nonstationary(extra=CURRENT),
     data=["cur.dat"])
deck("n_sl_wlev_obst", 10, "nonstationary S&L, changing water level, three obstacles",
     ["22fedc8", "22bc76d", "5e6a049", "36d71f7"],
     nonstationary(extra=WLEVEL + "\n" + OBSTACLES, numeric=STOPC_NONSTAT, minutes=15,
                   every=5), data=["wlev.dat"])
deck("n_bsbt", 4, "nonstationary BSBT", ["5e6a049", "36d71f7"],
     nonstationary(extra="PROP BSBT"))
deck("n_bsbt_wlev", 4, "nonstationary BSBT with a changing water level",
     ["5e6a049", "22bc76d", "36d71f7"],
     nonstationary(extra=WLEVEL + "\nPROP BSBT", numeric=STOPC_NONSTAT, minutes=15, every=5),
     data=["wlev.dat"])
deck("n_mud", 11, "nonstationary S&L, changing water level and a mud layer",
     ["22bc76d"],
     nonstationary(extra=WLEVEL, physics=PHYSICS + "\nMUD LAYER=0.3", numeric=STOPC_NONSTAT,
                   minutes=15, every=5), data=["wlev.dat"])
deck("n_calm", 7, "nonstationary without wind, waves entering a calm sea (CALM_STENCIL)",
     ["52270ec"], nonstationary(wind=False, physics=PHYSICS + "\nOFF QUAD\nINIT ZERO", numeric=STOPC_NONSTAT))
deck("n_calm_freeze0", 7, "as n_calm with FREEZE 0", ["52270ec"],
     nonstationary(wind=False, physics=PHYSICS + "\nOFF QUAD\nINIT ZERO", numeric=STOPC_NONSTAT + " FREEZE 0"), upstream=False,
     pair="n_calm")
deck("n_spherical", 5, "spherical coordinates, nonstationary S&L",
     ["52270ec"], spherical("nonstationary"))
deck("n_out_fields", 1, "output: 12 quantities incl. FORCE and TRANSP, every 3 minutes",
     ["8586b3b"], nonstationary(output=OUTPUT_BLOCK), blocks=["hs.blk", "fields.blk"])
deck("n_out_partitions", 1, "output: spectral partitions, every 3 minutes",
     ["8586b3b"], nonstationary(output=OUTPUT_PARTITIONS), blocks=["hs.blk", "parts.blk"])
deck("n_out_points", 2, "output: 1,000 points between the grid points (SWIPOL)",
     ["8586b3b"], nonstationary(output=OUTPUT_POINTS), data=["points.loc"],
     blocks=["hs.blk", "many.tbl"])

#  curvilinear, structured
deck("c_triad_dcta", 23, "curvilinear grid with 41.51 defaults (GEN3 WESTHUYSEN + default TRIAD DCTA)",
     [], curvilinear_stationary(
         physics=PHYSICS.replace("GEN3 KOMEN", "GEN3 WESTHUYSEN") + "\nTRIAD"),
     data=["curv.grd"])
deck("c_bkd_dissip", 23, "curvilinear grid with BREAKING BKD, DISS output and 500 POINTS (TABLE + SPECOUT)",
     [], curvilinear_stationary(
         physics=PHYSICS.replace("BREAKING CONSTANT 1.0 0.73", "BREAKING BKD"),
         output="POINTS 'MANY' FILE 'curv_points.loc'\n"
                "TABLE 'MANY' HEADER 'many.tbl' XP YP DEPTH HSIGN TM01 DIR DISS\n"
                "SPECOUT 'MANY' SPEC1D ABSOLUTE 'many.sp1'"),
     data=["curv.grd", "curv_points.loc"], blocks=["hs.blk", "many.tbl"])
deck("cn_sl_wlev_out", 23, "curvilinear nonstationary S&L with DYNDEP water level and 500 POINTS every 3 min",
     [], curvilinear_nonstationary(
         extra=WLEVEL,
         numeric=STOPC_NONSTAT,
         output="POINTS 'MANY' FILE 'curv_points.loc'\n"
                "TABLE 'MANY' HEADER 'many.tbl' XP YP DEPTH HSIGN TM01 DIR DISS OUTPUT 20260101.000000 3 MIN",
         minutes=15, every=5),
     data=["curv.grd", "wlev.dat", "curv_points.loc"], blocks=["hs.blk", "many.tbl"])

#  unstructured
deck("u_500", 16, "unstructured, 500 m mesh (about 18,000 vertices), stationary",
     ["eac0131", "d1325b3", "ea1111f"], unstructured("500 m", "stationary"),
     data=["mesh:500"])
deck("u_200", 16, "unstructured, 200 m mesh (114,426 vertices), stationary",
     ["eac0131", "d1325b3", "ea1111f"], unstructured("200 m", "stationary"),
     data=["mesh:200"])
deck("un_500", 13, "unstructured, 500 m mesh, nonstationary, 10 steps",
     ["eac0131", "d1325b3", "ea1111f"], unstructured("500 m", "nonstationary"),
     data=["mesh:500"])


def write_curv_grid(path: Path) -> None:
    """Write a curved, slightly non-orthogonal Voordelta grid with (0, 0) exception in corner (1..5, 1..5)."""
    xs: list[str] = []
    ys: list[str] = []
    for iy in range(CURV_MYC):
        v = iy / (CURV_MYC - 1)
        row_x: list[str] = []
        row_y: list[str] = []
        for ix in range(CURV_MXC):
            u = ix / (CURV_MXC - 1)
            if ix < 5 and iy < 5:
                x, y = 0.0, 0.0
            else:
                x = 24000.0 + 52000.0 * u + 3200.0 * math.sin(math.pi * v) + 2000.0 * u * v
                y = 384000.0 + 58000.0 * v + 2800.0 * math.sin(math.pi * u) - 1800.0 * u * (1.0 - v)
            row_x.append(f"{x:.2f}")
            row_y.append(f"{y:.2f}")
        xs.append(" ".join(row_x))
        ys.append(" ".join(row_y))
    path.write_text("\n".join(xs + ys) + "\n")


def write_curv_points(path: Path) -> None:
    """500 points inside the curved Voordelta domain."""
    rng = random.Random(20261209)
    lines = []
    for _ in range(500):
        x = 28000.0 + rng.random() * 28000.0
        y = 392000.0 + rng.random() * 46000.0
        lines.append(f"{x:.1f} {y:.1f}")
    path.write_text("\n".join(lines) + "\n")


def write_points(path: Path) -> None:
    """1,000 points between the grid points, in the wet western half."""
    rng = random.Random(20261201)
    lines = []
    for _ in range(1000):
        x = 22000.0 + rng.random() * 30000.0 + 137.0
        y = 385000.0 + rng.random() * 60000.0 + 211.0
        lines.append(f"{x:.1f} {y:.1f}")
    path.write_text("\n".join(lines) + "\n")


def mesh_module():
    spec = importlib.util.spec_from_file_location("generate_mesh", UNSTRUC / "generate_mesh.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_deck(d: Deck, text: str, data: tuple, out: Path) -> None:
    target = out / d.name
    if target.exists():
        shutil.rmtree(target)
    target.mkdir(parents=True)
    (target / "INPUT").write_text(text)
    shutil.copy(VOORDELTA / "voordelta.dep", target / "voordelta.dep")
    for item in data:
        if item in ("cur.dat",):
            shutil.copy(NONSTAT / "voordelta_nonstat_current" / item, target / item)
        elif item == "wlev.dat":
            shutil.copy(NONSTAT / "voordelta_nonstat_wlev" / item, target / item)
        elif item == "points.loc":
            write_points(target / item)
        elif item == "curv.grd":
            write_curv_grid(target / item)
        elif item == "curv_points.loc":
            write_curv_points(target / item)
        elif item.startswith("mesh:"):
            mesh_module().generate_mesh(target, float(item.split(":")[1]))
        else:
            raise ValueError(item)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outdir", nargs="?", type=Path)
    parser.add_argument("--decks", help="comma-separated subset")
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    chosen = DECKS
    if args.decks:
        wanted = set(args.decks.split(","))
        chosen = [x for x in DECKS if x[0].name in wanted]
        unknown = wanted - {x[0].name for x in chosen}
        if unknown:
            parser.error("unknown deck(s): " + ", ".join(sorted(unknown)))
    if args.list:
        for d, _ in chosen:
            print(f"{d.name:18s} route {d.route:2d}  {'' if d.upstream else '(fork only) '}{d.what}")
        return 0
    if args.outdir is None:
        parser.error("give OUTDIR or --list")
    args.outdir.mkdir(parents=True, exist_ok=True)
    for d, (text, data) in chosen:
        write_deck(d, text, data, args.outdir)
    #  the manifest always lists the whole suite, also when only some decks
    #  are (re)written
    manifest = [asdict(d) for d, _ in DECKS]
    (args.outdir / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print(f"{len(chosen)} decks in {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
