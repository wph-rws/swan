#!/usr/bin/env python3
"""Runs behind the numbers of NUMERIC ... COARSE (src/swan_coarse_init.f90).

Runs one deck several times, each time with another NUMERIC line, and compares
Hs on the computational grid with that of a reference run. A run is given as
NAME=NUMERIC-LINE; the line replaces the NUMERIC line of the deck, or is put
before COMPUTE when the deck has none. `NAME=` leaves the deck as it is. Each
run gets a new directory WORK/NAME; an existing one is refused.

    coarse_start.py deck DECK HS-BLOCK --exe SWAN --work DIR --reference NAME=LINE [--settled NAME=LINE] NAME=LINE ...
    coarse_start.py sorp --exe SWAN --work DIR --reference NAME=LINE [--settled NAME=LINE] NAME=LINE ...

`deck` takes any deck that writes Hs alone to a BLOCK file (HS-BLOCK). `sorp`
takes the corrected so-rp deck at the reference condition (u20_d310_lp300_open)
and adds a BLOCK with Hs; it also compares Hs at the output points.

The reference is a run that is forced to go on (NPNTS=101). With --settled a
second, shorter reference is run as well. What Hs still moves between the two
then counts, per point, as the uncertainty of the reference, as in
so-rp_swan/matrix/convergence_check.py: the differences are given over the
points where the reference moves less than 1 cm, and the number of points is
given that are more than 1 cm off even after subtracting that uncertainty.

For each run the script prints the iterations on the coarse grid and on the
full grid and the time. The time is only a measurement on a quiet machine
with pinned threads (--cpus); see AGENTS.md.

Examples (sphys with the numerics of so-rp, and so-rp itself):

    N="NUMERIC STOPC DREL=0.01 CURVAT=0.001"
    python3 doc/measurements/coarse_start.py deck examples/testmodels/sphys/INPUT hs.blk \\
        --exe build-modernization-openmp/bin/swan.exe --work /tmp/coarse-sphys --threads 2 --cpus 0,2 \\
        --reference "ref=$N NPNTS=101 STAT MXITST=600 ALFA=0.01" \\
        "extrap=$N NPNTS=98 STAT MXITST=600 ALFA=0.01 EXTRAP 10" \\
        "coarse2=$N NPNTS=98 STAT MXITST=600 ALFA=0.01 EXTRAP 10 COARSE 2"

    N="NUMERIC STOPC DABS=0.00 DREL=0.01 CURVAT=0.001"
    python3 doc/measurements/coarse_start.py sorp \\
        --exe build-modernization-openmp/bin/swan.exe --work /tmp/coarse-sorp --threads 4 --cpus 0,2,4,6 \\
        --reference "ref160=$N NPNTS=101 STAT MXITST=160 ALFA=0.01" \\
        --settled "ref80=$N NPNTS=101 STAT MXITST=80 ALFA=0.01" \\
        "plain=" "coarse4=$N NPNTS=98.0 STAT MXITST=40 ALFA=0.01 COARSE 4"
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ON_FULL_GRID = "NUMERIC COARSE: computation on the full grid"
SORP_TABLE = "dat/uitvoerpunten.tab"
SORP_BLOCK = "dat/hs.blk"


def with_numeric(deck: str, numeric: str) -> str:
    if not numeric:
        return deck
    if re.search(r"(?im)^NUM(ERIC)?\b.*$", deck):
        return re.sub(r"(?im)^NUM(ERIC)?\b.*$", numeric, deck, count=1)
    text, count = re.subn(r"(?im)^COMPUTE", numeric + "\nCOMPUTE", deck, count=1)
    if count != 1:
        raise ValueError("the deck has no NUMERIC and no COMPUTE line")
    return text


def sorp_deck() -> str:
    sys.path.insert(0, str(ROOT / "so-rp_swan/matrix"))
    import deck as deck_module

    conditions = json.loads((ROOT / "so-rp_swan/matrix/conditions.json").read_text())["conditions"]
    c = next(x for x in conditions if x["id"] == "u20_d310_lp300_open")
    text = deck_module.generate_deck(deck_module.Condition(
        c["id"], c["direction_deg"], c["wind_speed_ms"], c["water_level_cm"], c["osk_state"]))
    text, count = re.subn(r"(?m)^(POINTS 'locaties')",
                          f"BLOCK 'COMPGRID' NOHEAD '{SORP_BLOCK}' LAYOUT 3 HSIGN\n\\1", text, count=1)
    assert count == 1, "the so-rp template has changed shape"
    return text


def run(args, name: str, numeric: str) -> Path:
    work = args.work / name
    if work.exists():
        raise FileExistsError(f"refusing to reuse {work}")
    if args.mode == "sorp":
        sys.path.insert(0, str(ROOT / "so-rp_swan/matrix"))
        import deck as deck_module

        work.mkdir(parents=True)
        deck_module.stage_inputs(work)
        deck = sorp_deck()
    else:
        shutil.copytree(args.deck.parent, work, ignore=shutil.ignore_patterns("*.py", "*.md", "reference*"))
        deck = args.deck.read_text()
    (work / "INPUT").write_text(with_numeric(deck, numeric))
    command = [str(args.exe.resolve())]
    if args.cpus:
        command = ["taskset", "-c", args.cpus] + command
    started = time.monotonic()
    with open(work / "screen.log", "w") as screen:
        code = subprocess.run(command, cwd=work, stdout=screen, stderr=subprocess.STDOUT,
                              env=dict(os.environ, OMP_NUM_THREADS=str(args.threads))).returncode
    seconds = time.monotonic() - started
    report = (work / "PRINT").read_text(errors="replace")
    count = lambda text: max(map(int, re.findall(r"iteration\s+(\d+);", text)), default=0)
    parts = report.split(ON_FULL_GRID)
    coarse = count(parts[0]) if len(parts) == 2 else 0
    used = re.search(r"replaces the first guess in\s+(\d+)\s+of\s+(\d+)", report)
    print(f"{name}: exit {code}, {seconds:.1f} s, {coarse} iterations on the coarse grid, {count(parts[-1])} on the full grid"
          + (f", coarse solution used at {used.group(1)} of {used.group(2)} wet points" if used else ""), flush=True)
    return work


def block(path: Path) -> list[float]:
    return [float(value) for value in path.read_text().split()]


def table(path: Path) -> list[float]:
    return [float(line.split()[3]) for line in path.read_text(errors="replace").splitlines()
            if line.strip() and not line.lstrip().startswith("%")]


def compare(reference: list[float], settled: list[float] | None, values: list[float]) -> str:
    assert len(reference) == len(values), "the runs have a different number of points"
    wet = [i for i in range(len(reference)) if reference[i] > -1 and values[i] > -1]
    moves = (lambda i: abs(reference[i] - settled[i])) if settled else (lambda i: 0.0)
    quiet = [i for i in wet if moves(i) <= 0.01]
    d = [abs(values[i] - reference[i]) for i in quiet]
    clear = sum(1 for i in wet if abs(values[i] - reference[i]) - moves(i) > 0.01)
    text = (f"{len(wet)} wet points, mean Hs {sum(values[i] for i in quiet) / len(d):.4f} m "
            f"(reference {sum(reference[i] for i in quiet) / len(d):.4f}), mean difference {sum(d) / len(d) * 1000:.1f} mm, "
            f"rms {math.sqrt(sum(x * x for x in d) / len(d)) * 1000:.1f} mm, largest {max(d) * 1000:.0f} mm, "
            f"more than 1 cm at {sum(x > 0.01 for x in d)}")
    if settled:
        text += f" (over the {len(quiet)} points where the reference has settled; clearly more than 1 cm off: {clear})"
    return text


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("mode", choices=("deck", "sorp"))
    parser.add_argument("rest", nargs="+", help="for deck: DECK HS-BLOCK, then the runs as NAME=NUMERIC-LINE")
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--reference", required=True, help="NAME=NUMERIC-LINE of the long reference")
    parser.add_argument("--settled", help="NAME=NUMERIC-LINE of a shorter reference")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--cpus", help="CPU list for taskset")
    args = parser.parse_intermixed_args()
    runs = args.rest
    if args.mode == "deck":
        args.deck, hs_block, runs = Path(runs[0]), runs[1], runs[2:]
    else:
        hs_block = SORP_BLOCK

    specs = [args.reference] + ([args.settled] if args.settled else []) + runs
    work = {}
    for spec in specs:
        name, numeric = spec.split("=", 1)
        work[name] = run(args, name, numeric)
    names = [spec.split("=", 1)[0] for spec in specs]
    reference = work[names[0]]
    settled = work[names[1]] if args.settled else None
    for name in names[1:]:
        print(f"{name} against {names[0]}")
        if args.mode == "sorp":
            print("   output points:", compare(table(reference / SORP_TABLE),
                                               table(settled / SORP_TABLE) if settled else None,
                                               table(work[name] / SORP_TABLE)))
        print("   whole grid:   ", compare(block(reference / hs_block),
                                           block(settled / hs_block) if settled else None,
                                           block(work[name] / hs_block)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
