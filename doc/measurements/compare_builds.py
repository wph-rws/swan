#!/usr/bin/env python3
"""Compare the output of two builds of SWAN, byte for byte, on many small decks.

A change that is meant to leave the output as it was is checked here against
the build before the change: every output file of every deck must be equal.
The example decks are run, and beside them a set of small decks written by
this script, because the examples do not reach every path. The small decks
have a regular, a curvilinear and an unstructured grid, a current, a sector
of directions, an obstacle, refraction or the frequency shift switched off,
the explicit frequency shift, the limiters on c_theta and c_sigma, set-up,
other generation modes, the budgets as output, a test point, nonstationary
runs with BSBT, S&L and the GSE correction, and spherical coordinates. The
nonstationary decks also have a water level that changes in time (rising,
steady, falling until part of the grid is dry, and rising again), alone and
with an obstacle, a current, triads, a mud layer, the depth gradient for
refraction and a curvilinear grid, and a wind field with calm parts, no
wind at all, and a start from rest.

Each deck is run with the serial reference build, and its output is compared
with that of the serial build under test, of the OpenMP reference build on
four threads, and of the OpenMP build under test on one, two and four
threads. So the script also shows output that depends on the number of
threads, in either build.

  compare_builds.py --reference-serial A/bin/swan.exe --reference-openmp B/bin/swan.exe \\
                    --serial C/bin/swan.exe --openmp D/bin/swan.exe --work /tmp/compare

Build the four programs with the same compiler and flags (see AGENTS.md).
The exact-quadruplet decks take a minute each; --skip-slow leaves them out.
The file quad99999.bqf that those decks write differs from run to run with
one and the same program and is not compared. The unstructured Voordelta
example needs a mesh of 114,426 vertices and two minutes per run; it is only
run with --large-mesh.

The exit status is 0 if every file of every deck is equal, 1 otherwise.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
EXAMPLES = REPO / "examples"
NOT_COMPARED = {"INPUT", "PRINT", "Errfile", "norm_end", "swaninit", "quad99999.bqf"}
SLOW = {"quad_xnl", "quad_xnl52", "quad_xnl53"}

NX, NY = 20, 12
LX, LY = 7000.0, 6600.0
CIRCLE = "CIRCLE 36 0.04 1.0 24"
SECTOR = "SECTOR 190. 320. 13 0.04 1.0 24"
BOTTOM_GRID = "REGULAR -500. -500. 0. 20 12 400. 640."
CURRENT = f"INPGRID CURRENT {BOTTOM_GRID}\nREADINP CURRENT 1.0 'cur.dat' 3 0 FREE"
ITER3 = "NUMERIC STOPC NONSTAT MXITNS=3"
BUDGETS = "DISS LEA QB GENE GENW REDI REDQ REDT PROPA PROPX PROPT PROPS RADS DISB DISSU DISW"
OBSTACLE = "OBSTACLE TRANS 0.4 REFL 0.3 LINE 3000. 1000. 3000. 4000."


def depth(x: float, y: float) -> float:
    """A slope from 18 m to 4 m with a shoal in the middle."""
    d = 4.0 + 14.0 * (1 - x) + 5.0 * y - 6.0 * math.exp(-((x - 0.55) ** 2 + (y - 0.5) ** 2) / 0.03)
    return max(d, 1.5)


def rows(value) -> str:
    return "\n".join(
        " ".join(f"{value(i, j):.3f}" for i in range(NX + 1)) for j in range(NY + 1)
    ) + "\n"


def write_fields(directory: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "bot.bot").write_text(rows(lambda i, j: depth(i / NX, j / NY)))
    (directory / "cur.dat").write_text(
        rows(lambda i, j: 0.5 * math.sin(math.pi * j / NY) + 0.1 * i / NX)
        + rows(lambda i, j: -0.3 + 0.2 * i / NX)
    )


def structured(directory: Path, spec=CIRCLE, current="", extra="", quantities="", numeric="",
               generation="GEN3 KOMEN", curvilinear=False) -> None:
    write_fields(directory)
    if curvilinear:
        (directory / "grid.crd").write_text(
            rows(lambda i, j: LX * i / NX + 150.0 * math.sin(math.pi * j / NY))
            + rows(lambda i, j: LY * j / NY + 120.0 * math.sin(math.pi * i / NX))
        )
        grid = f"CGRID CURVILINEAR {NX} {NY} {spec}\nREADGRID COORDINATES 1. 'grid.crd' 3 0 0 FREE"
        west, south = "SEGMENT IJ 0 0 0 12", "SEGMENT IJ 0 0 20 0"
    else:
        grid = f"CGRID REGULAR 0. 0. 0. {LX} {LY} {NX} {NY} {spec}"
        west, south = "SIDE WEST", "SIDE SOUTH"
    (directory / "v.swn").write_text(f"""PROJECT 'VAR' '001'
SET LEVEL 0.0 NAUTICAL
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
{grid}
INPGRID BOTTOM {BOTTOM_GRID}
READINP BOTTOM 1.0 'bot.bot' 3 0 FREE
{current}
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC {west} CONSTANT PAR 2.0 9.0 250.0 25.0
BOUNDSPEC {south} CONSTANT PAR 2.0 9.0 250.0 25.0
{generation}
WIND 12. 260.
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
{extra}
BLOCK 'COMPGRID' NOHEADER 'v_hs.blk' LAYOUT 3 HSIGN DIR TM01 {quantities}
POINTS 'MID' 3500. 3300.
SPECOUT 'MID' SPEC2D ABSOLUTE 'v_mid.sp2'
NUMERIC STOPC NPNTS=101 STAT MXITST=12 {numeric}
COMPUTE
STOP
""")


#  Water levels at 0, 6, 12, 18, 24 and 30 minutes: a rise, a level that
#  stays the same for six minutes, a fall that dries the east of the grid, a dry spell
#  and a rise that wets it again.
WATER_LEVELS = (0.0, 0.8, 0.8, -6.5, -6.5, 0.5)


def water_level_file(partial: bool) -> str:
    """A nonstationary water level on a 3 x 2 grid; partial keeps the west column at 0."""
    blocks = []
    for k, level in enumerate(WATER_LEVELS):
        row = f"{0.0 if partial else level:.2f} {level:.2f} {level:.2f}"
        blocks.append(f"202601{1:02d}.00{6 * k:02d}00\n{row}\n{row}\n")
    return "".join(blocks)


def wind_file() -> str:
    """A nonstationary wind on a 3 x 2 grid: calm in the east at first, then
    wind everywhere, then calm everywhere."""
    fields = (((8.0, 0.0, 0.0), (2.0, 0.0, 0.0)),
              ((10.0, 9.0, 8.0), (3.0, 2.0, 1.0)),
              ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)))
    blocks = []
    for k, (u, v) in enumerate(fields):
        text = f"20260101.00{12 * k:02d}00\n"
        text += (" ".join(f"{x:.1f}" for x in u) + "\n") * 2
        text += (" ".join(f"{x:.1f}" for x in v) + "\n") * 2
        blocks.append(text)
    return "".join(blocks)


WLEVEL = ("INPGRID WLEVEL REGULAR 0. 0. 0. 2 1 3500. 6600. "
          "NONSTATIONARY 20260101.000000 6 MIN 20260101.003000\n"
          "READINP WLEVEL 1.0 'wlev.dat' 3 0 1 FREE")
WIND_FIELD = ("INPGRID WIND REGULAR 0. 0. 0. 2 1 3500. 6600. "
              "NONSTATIONARY 20260101.000000 12 MIN 20260101.002400\n"
              "READINP WIND 1.0 'wind.dat' 3 0 1 0 FREE")


def nonstationary(directory: Path, current="", extra="", generation="GEN3 KOMEN", quantities="",
                  propagation="", water_level="", wind="WIND 12. 260.",
                  initial="INITIAL PAR 0.5 5.0 250.0 25.0", numeric="", curvilinear=False) -> None:
    """A nonstationary deck; water_level is '', 'full' or 'partial'."""
    write_fields(directory)
    (directory / "wind.dat").write_text(wind_file())
    level = ""
    if water_level:
        (directory / "wlev.dat").write_text(water_level_file(water_level == "partial"))
        level = WLEVEL
    if curvilinear:
        (directory / "grid.crd").write_text(
            rows(lambda i, j: LX * i / NX + 150.0 * math.sin(math.pi * j / NY))
            + rows(lambda i, j: LY * j / NY + 120.0 * math.sin(math.pi * i / NX))
        )
        grid = f"CGRID CURVILINEAR {NX} {NY} {CIRCLE}\nREADGRID COORDINATES 1. 'grid.crd' 3 0 0 FREE"
        west, south = "SEGMENT IJ 0 0 0 12", "SEGMENT IJ 0 0 20 0"
    else:
        grid = f"CGRID REGULAR 0. 0. 0. {LX} {LY} {NX} {NY} {CIRCLE}"
        west, south = "SIDE WEST", "SIDE SOUTH"
    (directory / "v.swn").write_text(f"""PROJECT 'VARN' '001'
SET LEVEL 0.0 NAUTICAL
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
{grid}
INPGRID BOTTOM {BOTTOM_GRID}
READINP BOTTOM 1.0 'bot.bot' 3 0 FREE
{current}
{level}
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC {west} CONSTANT PAR 2.0 9.0 250.0 25.0
BOUNDSPEC {south} CONSTANT PAR 2.0 9.0 250.0 25.0
{initial}
{generation}
{wind}
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
{propagation}
{extra}
{numeric}
BLOCK 'COMPGRID' NOHEADER 'v_hs.blk' LAYOUT 3 HSIGN DIR TM01 {quantities} OUTPUT 20260101.000000 10 MIN
POINTS 'MID' 3500. 3300.
SPECOUT 'MID' SPEC2D ABSOLUTE 'v_mid.sp2' OUTPUT 20260101.003000 30 MIN
COMPUTE NONSTATIONARY 20260101.000000 2 MIN 20260101.003000
STOP
""")


def spherical(directory: Path) -> None:
    """The example deck in spherical coordinates, with a current as well."""
    directory.mkdir(parents=True, exist_ok=True)
    shutil.copy(EXAMPLES / "spherical" / "shoal.bot", directory / "shoal.bot")
    deck = (EXAMPLES / "spherical" / "spherical.swn").read_text()
    (directory / "cur.dat").write_text("0.5 0.6\n0.4 0.7\n-0.3 -0.2\n-0.4 -0.1\n")
    deck = deck.replace(
        "BOUND SHAPESPEC",
        "INPGRID CURRENT REGULAR 4.0 52.0 0. 1 1 0.10 0.06\n"
        "READINP CURRENT 1.0 'cur.dat' 3 0 FREE\nBOUND SHAPESPEC",
    )
    (directory / "v.swn").write_text(deck)


def unstructured(directory: Path, mesh: Path, spec=CIRCLE, current=False, extra="", quantities="",
                 numeric="NUMERIC STOPC NPNTS=101 STAT MXITST=10") -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for suffix in ("node", "ele"):
        shutil.copy(mesh / f"voordelta_unstructured.{suffix}", directory / f"mesh.{suffix}")
    shutil.copy(EXAMPLES / "voordelta" / "voordelta.dep", directory / "voordelta.dep")
    (directory / "cur.dat").write_text("0.5 0.6\n0.4 0.7\n-0.3 -0.2\n-0.4 -0.1\n")
    field = ""
    if current:
        field = ("INPGRID CURRENT REGULAR 20000.0 380000.0 0.0 1 1 65000.0 70000.0\n"
                 "READINP CURRENT 1.0 'cur.dat' 3 0 FREE")
    (directory / "v.swn").write_text(f"""PROJECT 'VARU' '001'
SET LEVEL 0.0 NAUTICAL
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID UNSTRUCTURED {spec}
READGRID UNSTRUCTURED TRIANGLE 'mesh'
INPGRID BOTTOM REGULAR 20000.0 380000.0 0.0 260 280 250.0 250.0 EXCEPTION -999.0
READINP BOTTOM 1.0 'voordelta.dep' 3 0 FREE
{field}
WIND 15.0 270.0
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE 1 CONSTANT PAR 2.0 7.5 270.0 25.0
GEN3 KOMEN
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
{extra}
FRAME 'MAP' 20000.0 380000.0 0.0 65000.0 70000.0 65 70
BLOCK 'MAP' NOHEADER 'v_hs.blk' LAYOUT 3 HSIGN DIR TM01 {quantities}
POINTS 'SITES' 30000.0 430000.0 45000.0 420000.0 55000.0 440000.0
SPECOUT 'SITES' SPEC2D ABSOLUTE 'v_sites.sp2'
{numeric}
COMPUTE
STOP
""")


def mesh_generator():
    path = EXAMPLES / "voordelta_unstructured" / "generate_mesh.py"
    spec = importlib.util.spec_from_file_location("generate_mesh", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_small_decks(root: Path) -> list[tuple[str, Path, str]]:
    """Write the small decks; return (name, directory, deck file) for each."""
    s, n, u = structured, nonstationary, unstructured
    sector_u = "SECTOR 200. 340. 14 0.04 1.0 24"
    mesh = root / "mesh-1000"
    mesh_generator().generate_mesh(mesh, 1000.0)
    made = {
        "s_base": lambda d: s(d),
        "s_norefr": lambda d: s(d, extra="OFF REFRAC"),
        "s_nofshift": lambda d: s(d, extra="OFF FSHIFT"),
        "s_norefr_nofshift": lambda d: s(d, extra="OFF REFRAC\nOFF FSHIFT"),
        "s_sector": lambda d: s(d, spec=SECTOR),
        "s_budgets": lambda d: s(d, quantities=BUDGETS),
        "s_obstacle": lambda d: s(d, extra=OBSTACLE),
        "s_obstacle_budgets": lambda d: s(d, extra=OBSTACLE, quantities=BUDGETS),
        "s_current": lambda d: s(d, current=CURRENT),
        "s_current_norefr": lambda d: s(d, current=CURRENT, extra="OFF REFRAC"),
        "s_current_sector": lambda d: s(d, current=CURRENT, spec=SECTOR),
        "s_current_budgets": lambda d: s(d, current=CURRENT, quantities=BUDGETS),
        "s_current_obstacle": lambda d: s(d, current=CURRENT, extra=OBSTACLE),
        "s_current_sigexpl": lambda d: s(d, current=CURRENT, extra="NUMERIC SIGEXPL"),
        "s_current_ctheta": lambda d: s(d, current=CURRENT, extra="NUMERIC CTHETA 0.9"),
        "s_current_csigma": lambda d: s(d, current=CURRENT, extra="NUMERIC CSIGMA 0.9"),
        "s_ctheta": lambda d: s(d, extra="NUMERIC CTHETA 0.9"),
        "s_bsbt": lambda d: s(d, extra="PROP BSBT"),
        "s_setup": lambda d: s(d, extra="SETUP"),
        "s_janssen": lambda d: s(d, generation="GEN3 JANSSEN"),
        "s_westhuysen": lambda d: s(d, generation="GEN3 WESTH"),
        "s_gen1": lambda d: s(d, generation="GEN1"),
        "s_triad": lambda d: s(d, extra="TRIAD"),
        "s_mud_triad": lambda d: s(d, extra="MUD LAYER=0.3\nTRIAD ITRIAD=1"),
        "s_residual": lambda d: s(d, numeric="RESIDUAL 0"),
        "s_testpoint": lambda d: s(
            d, extra="TEST 1 0 POINTS XY 3500. 3300. S1D 'v_s1d.spc' S2D 'v_s2d.spc'"),
        "s_alfa": lambda d: s(d, numeric="ALFA=0.01"),
        "s_limiter_off": lambda d: s(d, numeric="LIMITER=1000."),
        "c_base": lambda d: s(d, curvilinear=True),
        "c_current": lambda d: s(d, curvilinear=True, current=CURRENT),
        "c_budgets_obstacle": lambda d: s(d, curvilinear=True, quantities=BUDGETS, extra=OBSTACLE),
        "c_sector": lambda d: s(d, curvilinear=True, spec=SECTOR),
        "n_base": lambda d: n(d),
        "n_current": lambda d: n(d, current=CURRENT),
        "n_current_budgets_obstacle": lambda d: n(d, current=CURRENT, quantities=BUDGETS, extra=OBSTACLE),
        "n_janssen": lambda d: n(d, generation="GEN3 JANSSEN"),
        "n_bsbt_current": lambda d: n(d, current=CURRENT, propagation="PROP BSBT"),
        "n_gse": lambda d: n(d, propagation="PROP GSE 1 HR"),
        #  a water level that changes in time, three iterations per step
        "n_wlev": lambda d: n(d, water_level="full", numeric=ITER3),
        "n_wlev_partial": lambda d: n(d, water_level="partial", numeric=ITER3),
        "n_wlev_1iter": lambda d: n(d, water_level="full"),
        "n_wlev_obstacle": lambda d: n(d, water_level="full", extra=OBSTACLE, numeric=ITER3),
        "n_wlev_obstacle_bsbt": lambda d: n(d, water_level="full", extra=OBSTACLE,
                                            propagation="PROP BSBT", numeric=ITER3),
        "n_wlev_current": lambda d: n(d, water_level="full", current=CURRENT, numeric=ITER3),
        "n_wlev_current_obstacle": lambda d: n(d, water_level="full", current=CURRENT,
                                               extra=OBSTACLE, numeric=ITER3),
        "n_wlev_triad": lambda d: n(d, water_level="full", extra="TRIAD", numeric=ITER3),
        "n_wlev_lta": lambda d: n(d, water_level="full", extra="TRIAD ITRIAD=1", numeric=ITER3),
        "n_wlev_mud": lambda d: n(d, water_level="full", extra="MUD LAYER=0.3", numeric=ITER3),
        "n_wlev_mud_triad": lambda d: n(d, water_level="full", extra="MUD LAYER=0.3\nTRIAD",
                                        numeric=ITER3),
        "n_wlev_gradk_dep": lambda d: n(d, water_level="full",
                                        numeric=ITER3 + "\nNUMERIC DIRIMPL CDD=0.5 DEP"),
        "n_wlev_gse": lambda d: n(d, water_level="full", propagation="PROP GSE 1 HR", numeric=ITER3),
        "n_wlev_budgets": lambda d: n(d, water_level="full", quantities=BUDGETS, numeric=ITER3),
        "n_wlev_testpoint": lambda d: n(
            d, water_level="full", numeric=ITER3,
            extra="TEST 1 0 POINTS XY 3500. 3300. S1D 'v_s1d.spc' S2D 'v_s2d.spc'"),
        "n_wlev_curvilinear": lambda d: n(d, water_level="full", curvilinear=True, numeric=ITER3),
        #  wind that varies in space and time, and no wind at all, from rest
        "n_wind_field": lambda d: n(d, wind=WIND_FIELD, initial="", numeric=ITER3),
        "n_wind_field_wlev": lambda d: n(d, wind=WIND_FIELD, initial="", water_level="full",
                                         numeric=ITER3),
        "n_calm": lambda d: n(d, wind="", initial="", generation="GEN3 KOMEN\nOFF QUAD", numeric=ITER3),
        "n_uniform_wind_rest": lambda d: n(d, initial="", numeric=ITER3),
        "spherical_current": spherical,
        "u_base": lambda d: u(d, mesh),
        "u_norefr": lambda d: u(d, mesh, extra="OFF REFRAC"),
        "u_norefr_nofshift": lambda d: u(d, mesh, extra="OFF REFRAC\nOFF FSHIFT"),
        "u_sector": lambda d: u(d, mesh, spec=sector_u),
        "u_budgets": lambda d: u(d, mesh, quantities=BUDGETS),
        "u_current": lambda d: u(d, mesh, current=True),
        "u_current_budgets": lambda d: u(d, mesh, current=True, quantities=BUDGETS),
        "u_current_sector": lambda d: u(d, mesh, current=True, spec=sector_u),
        "u_current_sigexpl": lambda d: u(d, mesh, current=True, extra="NUMERIC SIGEXPL"),
        "u_obstacle": lambda d: u(
            d, mesh, extra="OBSTACLE TRANS 0.4 REFL 0.3 LINE 40000. 400000. 40000. 430000."),
        "u_accur": lambda d: u(d, mesh, numeric="NUMERIC ACCUR 0.02 0.02 0.02 101. STAT 10"),
        "u_residual": lambda d: u(d, mesh, numeric="NUMERIC STOPC NPNTS=101 STAT MXITST=10 RESIDUAL 0"),
        "u_ctheta": lambda d: u(d, mesh, extra="NUMERIC CTHETA 0.9"),
    }
    decks = []
    for name, write in made.items():
        directory = root / "decks" / name
        write(directory)
        decks.append((name, directory, "v.swn"))
    return decks


def example_decks(root: Path, skip_slow: bool, large_mesh: bool) -> list[tuple[str, Path, str]]:
    decks = []
    for deck in sorted(EXAMPLES.rglob("*.swn")):
        name = deck.stem
        if skip_slow and name in SLOW:
            continue
        if name == "voordelta_unstructured":
            if not large_mesh:
                continue
            #  the deck reads '../voordelta/voordelta.dep' and a generated mesh
            directory = root / "decks" / "voordelta_unstructured_tree" / "voordelta_unstructured"
            directory.mkdir(parents=True, exist_ok=True)
            module = mesh_generator()
            module.generate_mesh(directory, module.DEFAULT_SPACING)
            shutil.copy(deck, directory / deck.name)
            sibling = directory.parent / "voordelta"
            sibling.mkdir(exist_ok=True)
            shutil.copy(EXAMPLES / "voordelta" / "voordelta.dep", sibling / "voordelta.dep")
            decks.append((name, directory, deck.name))
            continue
        decks.append((name, deck.parent, deck.name))
    return decks


def run(program: str, source: Path, deck: str, work: Path, threads: int, cpus: str) -> dict:
    """Run one deck in a fresh copy of its directory; return its output files."""
    if work.exists():
        shutil.rmtree(work)
    ignore = shutil.ignore_patterns("reference*", "__pycache__", "*.py", "*.md", "*.ps1", "*.f90")
    if source.parent.name.endswith("_tree"):
        #  a deck that reads a file beside its own directory
        shutil.copytree(source.parent, work, ignore=ignore)
        run_directory = work / source.name
    else:
        shutil.copytree(source, work, ignore=ignore)
        run_directory = work
    before = {p.name: p.stat().st_mtime_ns for p in run_directory.iterdir() if p.is_file()}
    shutil.copy(run_directory / deck, run_directory / "INPUT")
    environment = dict(os.environ, OMP_NUM_THREADS=str(threads))
    command = [program] if not cpus else ["taskset", "-c", cpus, program]
    try:
        status = subprocess.run(command, cwd=run_directory, env=environment,
                                capture_output=True, timeout=3600).returncode
    except subprocess.TimeoutExpired:
        status = "timeout"
    files = {}
    for path in sorted(run_directory.iterdir()):
        if not path.is_file() or path.name in NOT_COMPARED or path.suffix == ".swn":
            continue
        if before.get(path.name) == path.stat().st_mtime_ns:
            continue
        files[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return {"status": status, "finished": (run_directory / "norm_end").exists(), "files": files}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference-serial", required=True, help="serial build before the change")
    parser.add_argument("--reference-openmp", required=True, help="OpenMP build before the change")
    parser.add_argument("--serial", required=True, help="serial build under test")
    parser.add_argument("--openmp", required=True, help="OpenMP build under test")
    parser.add_argument("--work", required=True, type=Path, help="directory for the decks and the runs")
    parser.add_argument("--cpus", default="", help="CPUs for taskset, for example 0,2,4,6 (default: no pinning)")
    parser.add_argument("--skip-slow", action="store_true", help="leave out the exact-quadruplet decks")
    parser.add_argument("--large-mesh", action="store_true", help="also run the unstructured Voordelta example")
    parser.add_argument("--only", nargs="*", help="run only the decks with these names")
    arguments = parser.parse_args()

    for program in (arguments.reference_serial, arguments.reference_openmp, arguments.serial, arguments.openmp):
        if not Path(program).is_file():
            parser.error(f"no such program: {program}")
    root = arguments.work.resolve()
    root.mkdir(parents=True, exist_ok=True)
    decks = example_decks(root, arguments.skip_slow, arguments.large_mesh) + write_small_decks(root)
    if arguments.only:
        decks = [deck for deck in decks if deck[0] in arguments.only]

    builds = [
        ("serial", arguments.serial, 1),
        ("reference openmp 4", arguments.reference_openmp, 4),
        ("openmp 1", arguments.openmp, 1),
        ("openmp 2", arguments.openmp, 2),
        ("openmp 4", arguments.openmp, 4),
    ]
    different = 0
    for name, source, deck in decks:
        reference = run(arguments.reference_serial, source, deck, root / "runs" / name / "reference",
                        1, arguments.cpus)
        notes = []
        if not reference["files"] or not reference["finished"]:
            notes.append("the reference run wrote no output or did not finish")
        for label, program, threads in builds:
            result = run(program, source, deck, root / "runs" / name / label.replace(" ", "_"),
                         threads, arguments.cpus)
            names = set(reference["files"]) | set(result["files"])
            unequal = sorted(f for f in names if reference["files"].get(f) != result["files"].get(f))
            if unequal or result["status"] != reference["status"] or result["finished"] != reference["finished"]:
                notes.append(f"{label}: {', '.join(unequal) or 'run ended differently'}")
        if notes:
            different += 1
        print(f"{'DIFFERENT' if notes else 'same':9s} {name:28s} {len(reference['files'])} file(s)"
              + ("  " + "; ".join(notes) if notes else ""), flush=True)
    print(f"{len(decks)} deck(s), {different} with a difference")
    return 1 if different else 0


if __name__ == "__main__":
    sys.exit(main())
