"""The speed suite of benchmarks/speed_decks.py stays complete.

Every deck must be written with the files it reads, every deck must be named
in benchmarks/speed-test-plan.md, and every route of the plan that names a
deck of the generator must find it. This does not run SWAN; whether each deck
runs on the fork and on upstream was checked when the deck was added.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
GENERATOR = REPO / "benchmarks" / "speed_decks.py"
PLAN = REPO / "benchmarks" / "speed-test-plan.md"


def test_every_deck_is_written_with_its_files(tmp_path):
    subprocess.run([sys.executable, str(GENERATOR), str(tmp_path)], check=True,
                   capture_output=True)
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest, "the manifest lists no decks"
    for deck in manifest:
        directory = tmp_path / deck["name"]
        text = (directory / "INPUT").read_text()
        for name in re.findall(r"'([^']+\.(?:dep|dat|loc))'", text):
            assert (directory / name).is_file(), f"{deck['name']} reads {name}, which is missing"
        if "READGRID UNSTRUCTURED" in text:
            assert (directory / "voordelta_unstructured.node").is_file()
            assert (directory / "voordelta_unstructured.ele").is_file()
        for block in deck["blocks"]:
            assert f"'{block}'" in text, f"{deck['name']} does not write {block}"
        if deck["pair"]:
            assert deck["pair"] in {d["name"] for d in manifest}


def test_every_deck_is_in_the_plan_and_every_planned_deck_exists():
    listing = subprocess.run([sys.executable, str(GENERATOR), "--list"], check=True,
                             capture_output=True, text=True).stdout
    names = {line.split()[0] for line in listing.splitlines() if line.strip()}
    plan = PLAN.read_text()
    for name in names:
        assert f"`{name}`" in plan, f"deck {name} is not in the plan"
    planned = set(re.findall(r"`((?:s|n|u|un)_[a-z0-9_]+)`", plan))
    assert planned <= names, f"the plan names decks that do not exist: {sorted(planned - names)}"
