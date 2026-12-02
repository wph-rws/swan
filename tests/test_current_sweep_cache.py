"""Fixed-depth nonstationary current runs must match the uncached path.

With a current, SWP_CACHE_PREPARE caches the sweep stencil, per-frequency
sector limits and current gradients across iterations, and reuses the cache
across fixed-depth nonstationary time steps when the current is unchanged.
When the current changes between time steps, the cache must be rebuilt so
the new current takes effect.

This test runs a small nonstationary deck with a time-varying current (first
constant across two steps, then reversed) and checks that the cached path
matches the uncached path (enabled by a TEST point) within rounding, is
byte-identical at 1 and 4 threads, and reflects the reversed current.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import numpy as np

from swan_executable import swan_executable

NX, NY = 12, 10

DECK = """PROJECT 'CURC' '001'
SET LEVEL 0.0 NAUTICAL
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0. 0. 0. 6000.0 5000.0 12 10 CIRCLE 36 0.04 1.0 24
INPGRID BOTTOM REGULAR 0. 0. 0. 12 10 500. 500.
READINP BOTTOM 1.0 'bot.bot' 3 0 FREE
INPGRID CURRENT REGULAR 0. 0. 0. 1 1 6000. 5000. NONSTATIONARY 20260101.000000 10 MIN 20260101.003000
READINP CURRENT 1.0 'cur.dat' 1 0 1 FREE
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 2.0 8.0 270.0 25.0
INITIAL PAR 0.5 5.0 270.0 25.0
GEN3 KOMEN
WIND 12. 270.
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
NUMERIC STOPC NONSTAT MXITNS=3
TABLE 'COMPGRID' NOHEADER 'hs.tbl' HSIGN OUTPUT 20260101.000000 10 MIN
{test}COMPUTE NONSTATIONARY 20260101.000000 5 MIN 20260101.003000
STOP
"""


def _write_cur(path: Path, reverse: bool = True) -> None:
    # Step 00:00 and 00:10 share (+0.6, 0.1) to exercise cache reuse;
    # 00:20 and 00:30 reverse to (-0.6, -0.2) to exercise cache invalidation.
    second = (-0.6, -0.2) if reverse else (0.6, 0.1)
    fields = [
        ("20260101.000000", 0.6, 0.1),
        ("20260101.001000", 0.6, 0.1),
        ("20260101.002000", second[0], second[1]),
        ("20260101.003000", second[0], second[1]),
    ]
    lines: list[str] = []
    for stamp, ux, uy in fields:
        lines.append(stamp)
        for val in (ux, uy):
            lines.append(f"{val:.2f} {val:.2f}")
            lines.append(f"{val:.2f} {val:.2f}")
    path.write_text("\n".join(lines) + "\n")


def _run(directory: Path, test_point: bool, threads: int, reverse: bool = True) -> bytes:
    directory.mkdir()
    bot = "\n".join(
        " ".join(f"{15.0 - 0.8 * i:.2f}" for i in range(NX + 1))
        for _ in range(NY + 1)
    ) + "\n"
    (directory / "bot.bot").write_text(bot)
    _write_cur(directory / "cur.dat", reverse=reverse)
    test = "TEST 1 0 POINTS XY 3000. 2500. S1D 'test.spc'\n" if test_point else ""
    (directory / "INPUT").write_text(DECK.format(test=test))
    result = subprocess.run(
        [swan_executable()],
        cwd=directory,
        capture_output=True,
        text=True,
        timeout=300,
        env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
    )
    assert result.returncode == 0 and (directory / "norm_end").exists(), (
        (directory / "PRINT").read_text(errors="replace")[-2000:]
    )
    return (directory / "hs.tbl").read_bytes()


def test_current_sweep_cache_reuse_and_invalidation(tmp_path):
    cached_1 = _run(tmp_path / "cached-1", False, 1)
    cached_4 = _run(tmp_path / "cached-4", False, 4)
    uncached = _run(tmp_path / "uncached-1", True, 1)
    constant = _run(tmp_path / "constant-1", False, 1, reverse=False)

    assert cached_4 == cached_1, "cached current run differs between 1 and 4 threads"

    a = np.fromstring(cached_1.decode(), sep=" ")
    b = np.fromstring(uncached.decode(), sep=" ")
    c = np.fromstring(constant.decode(), sep=" ")
    assert a.size == b.size and a.size > 0
    max_diff = float(np.max(np.abs(a - b)))
    # E12.4 formatting quantises Hs near 1.6 m in 1 mm steps (0.001 m).
    assert max_diff <= 1.1e-3, f"cached vs uncached Hs differs by {max_diff:.6f} m"
    rev_diff = float(np.max(np.abs(a - c)))
    assert rev_diff > 0.05, f"reversing current barely changed Hs ({rev_diff:.4f} m)"
