#!/usr/bin/env python3
"""Compare the Hsig block files of two SWAN runs (round of 23 November 2026).

  compare_hs.py REF_DIR OTHER_DIR BLOCKFILE [ITERATION_FILE]

Reads every number of the two block files (LAYOUT 3, no header), and reports
over the points that are wet in both (Hsig > -9, the exception value): the
number of points, how many differ, the largest and the rms difference in mm,
and the mean Hsig of each. Points wet in one run only are counted apart; so
are NaN values. With ITERATION_FILE (the PRINT file name), it also reports the
number of iterations of each run.
"""
import math
import re
import sys
from pathlib import Path


def numbers(path):
    vals = []
    for line in path.read_text().split("\n"):
        for t in line.split():
            vals.append(float(t))
    return vals


def iterations(d, name):
    for p in [d / name] + sorted(d.glob("PRINT*")):
        if p.exists():
            its = re.findall(r"iteration\s+(\d+)", p.read_text(errors="replace"))
            if its:
                return int(its[-1])
    return None


ref, oth, blk = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
a, b = numbers(ref / blk), numbers(oth / blk)
assert len(a) == len(b), (len(a), len(b))
nan = sum(1 for x in a + b if math.isnan(x))
wet = [(x, y) for x, y in zip(a, b) if x > -8.9 and y > -8.9]
one = sum(1 for x, y in zip(a, b) if (x > -8.9) != (y > -8.9))
d = [1000 * (y - x) for x, y in wet]
rms = math.sqrt(sum(v * v for v in d) / len(d)) if d else 0.0
print(f"{oth.name} against {ref.name}: wet {len(wet)}, differ {sum(1 for v in d if v)}, "
      f"max {max(map(abs, d), default=0):.2f} mm, rms {rms:.3f} mm, "
      f"mean {sum(x for x, _ in wet) / len(wet):.5f} / {sum(y for _, y in wet) / len(wet):.5f} m, "
      f"wet in one only {one}, NaN {nan}", end="")
if len(sys.argv) > 4:
    print(f", iterations {iterations(ref, sys.argv[4])} / {iterations(oth, sys.argv[4])}", end="")
print()
