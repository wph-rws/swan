#!/usr/bin/env python3
"""Write the Columbia River decks for the timing under Windows.

The validation case columbia_river (validation/cases/columbia_river.json) has
21 stationary hours, each a chain of four nested decks (pnw, pnw_250, cr_80,
gh_80). scripts/validate.py prepares its input once and caches it under
~/.cache/swan-validation (or $SWAN_VALIDATION_DATA). This script copies that
input to a directory of its own and writes, for every deck, the deck as the
runner gives it to SWAN (prepare_deck: the spectral output at the four buoys
added) as prep_<deck>, and chain.txt with the order of the 84 decks.
benchmarks/windows/columbia_2026_11_24.ps1 then runs the chain.

Usage: python3 doc/measurements/columbia_decks.py <directory>
Run `python3 scripts/validate.py --case columbia_river ...` once first, so
that the prepared input exists.
"""
import json
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import validate  # noqa: E402


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    target = Path(sys.argv[1])
    case = json.loads((REPO / "validation/cases/columbia_river.json").read_text())
    cache = Path(os.environ.get("SWAN_VALIDATION_DATA", Path.home() / ".cache" / "swan-validation"))
    inputs = sorted((cache / "columbia_river").glob("input-*"), key=lambda p: p.stat().st_mtime)
    if not inputs:
        print(f"no prepared input under {cache / 'columbia_river'}; run scripts/validate.py first")
        return 1
    source = inputs[-1]
    if target.exists():
        shutil.rmtree(target)
    target.mkdir(parents=True)
    for path in source.iterdir():
        if path.suffix != ".swn" and not path.name.startswith("obs_"):
            shutil.copy2(path, target / path.name)
    shutil.copy2(source / case["points_file"], target / validate.POINTS_FILE)
    order = []
    for run in case["runs"]:
        for deck in run["deck"]:
            text = validate.prepare_deck((source / deck).read_text(), [], set())
            (target / f"prep_{deck}").write_text(text.replace("\n", "\r\n"))
            order.append(deck)
    (target / "chain.txt").write_text("\r\n".join(order) + "\r\n")
    print(f"{len(case['runs'])} hours, {len(order)} decks from {source} in {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
