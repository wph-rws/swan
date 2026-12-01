#!/usr/bin/env python3
"""Make one table of a round of benchmarks/windows/speed_suite.ps1.

    python3 benchmarks/speed_suite_report.py RESULTS [--manifest DECKS/manifest.json]
            [--names "e399889,6cfde02"] [--markdown]

RESULTS holds one directory per deck with the runs-<deck>.csv that
speed_vs_upstream.ps1 writes. For every deck and number of workers the table
gives the median time of the other program and of the fork, and the factor
(other / fork; above 1 the fork is faster). The last column says whether
every run of one program gave the same output at every number of workers
(the checksums of its block and table files): "same" when both programs did,
otherwise which one did not. Equal output between the two programs is not
asked; how large a difference is, quick_check.py tells.

With --manifest, a fork-only deck that is paired with another deck (an
option, on against off) also gets the factor of its pair against it, from
the fork's own times.
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
import sys
from pathlib import Path


def load(results: Path) -> dict[str, list[dict]]:
    decks = {}
    for directory in sorted(p for p in results.iterdir() if p.is_dir()):
        runs = list(directory.glob("runs-*.csv"))
        if not runs:
            continue
        with runs[0].open(encoding="utf-8-sig") as f:
            decks[directory.name] = [r for r in csv.DictReader(f)]
    return decks


def medians(rows: list[dict]) -> dict[tuple[str, int], float]:
    times: dict[tuple[str, int], list[float]] = {}
    for r in rows:
        if r["exit_code"] != "0":
            continue
        times.setdefault((r["build"], int(r["workers"])), []).append(float(r["seconds"]))
    return {k: statistics.median(v) for k, v in times.items()}


def same_answer(rows: list[dict]) -> str:
    bad = []
    for build in sorted({r["build"] for r in rows}):
        sums = {r["output_checksum"] for r in rows if r["build"] == build}
        if len(sums) != 1:
            bad.append(build)
    failed = [r for r in rows if r["exit_code"] != "0"]
    text = "same" if not bad else "differs: " + ", ".join(bad)
    return text + (f"; {len(failed)} runs failed" if failed else "")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--names", default="other,fork",
                        help="names of the two programs, the other first")
    parser.add_argument("--markdown", action="store_true")
    args = parser.parse_args()
    other_name, fork_name = args.names.split(",")
    decks = load(args.results)
    manifest = {}
    if args.manifest:
        manifest = {d["name"]: d for d in json.loads(args.manifest.read_text())}
    order = [n for n in manifest if n in decks] + [n for n in decks if n not in manifest]

    header = ["deck", "route", "workers", f"{other_name} s", f"{fork_name} s", "factor", "output"]
    lines = []
    for name in order:
        rows = decks[name]
        med = medians(rows)
        route = str(manifest.get(name, {}).get("route", ""))
        answer = same_answer(rows)
        pair = manifest.get(name, {}).get("pair")
        pair_med = medians(decks[pair]) if pair and pair in decks else {}
        for workers in sorted({w for _, w in med}):
            other = med.get(("upstream", workers))
            fork = med.get(("fork", workers))
            factor = f"{other / fork:.2f}" if other and fork else ""
            note = answer
            if pair_med.get(("fork", workers)) and fork:
                note += f"; {pair} / this = {pair_med[('fork', workers)] / fork:.2f}"
            lines.append([name, route, str(workers),
                          f"{other:.2f}" if other else "", f"{fork:.2f}" if fork else "",
                          factor, note])
            answer = ""
            route = ""
    if args.markdown:
        print("| " + " | ".join(header) + " |")
        print("|" + "|".join("---:" if i in (2, 3, 4, 5) else "---" for i in range(len(header))) + "|")
        for line in lines:
            print("| " + " | ".join(line) + " |")
    else:
        widths = [max(len(h), *(len(l[i]) for l in lines)) if lines else len(h)
                  for i, h in enumerate(header)]
        print("  ".join(h.ljust(w) for h, w in zip(header, widths)))
        for line in lines:
            print("  ".join(c.ljust(w) for c, w in zip(line, widths)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
