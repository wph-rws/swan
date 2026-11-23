"""A system that SIP cannot solve must not be replaced by a direct solution.

SWSIP solves the spectral system of a grid point that has a frequency shift.
When every frequency of the sweep has the same, non-periodic, range of
directions it takes a fast path, and when the system has no coupling
between frequencies that path solves it directly, with one Thomas solve per
frequency. Near a blocking point the right-hand side or a pivot can be so
large or so small that the solution grows without bound. SIP has two tests
for this: it gives up when the sum of squares of a residual exceeds 1E8, and
it accepts an iterate only when the residual before it is within the
required accuracy. It then keeps the old action density and counts the
point as not converged. The fast path keeps the same two tests.

On this deck one node of the wind field holds a corrupt value, 2E7 m/s: a
time line of a wind file read as data. SIP gives up on the few points whose
system that makes unsolvable and keeps their old values. A direct solve
without the tests would accept action densities of order 1E28 there, and
the whole southern row of the grid would end with Hs = 0 (with a corrupt
current as well, every point but the first column). Realistic decks,
including strong opposing currents, never reach these tests.
"""
from __future__ import annotations

import math
import subprocess

from swan_executable import swan_executable

NX, NY, DX = 30, 15, 200.0

DECK = f"""PROJECT 'SIPB' '001'
SET NAUTICAL
MODE STATIONARY TWODIMENSIONAL
CGRID REGULAR 0. 0. 0. {NX * DX} {NY * DX} {NX} {NY} SECTOR 200. 320. 16 0.05 1.0 23
INPGRID BOTTOM REGULAR 0. 0. 0. {NX} {NY} {DX} {DX}
READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE
INPGRID CURRENT REGULAR 0. 0. 0. 2 2 3000. 1500.
READINP CURRENT 1.0 'cur.dat' 3 0 0 FREE
INPGRID WIND REGULAR 0. 0. 0. 2 2 3000. 1500.
READINP WIND 1.0 'wind.dat' 3 0 0 FREE
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 1.5 6.0 260.0 20.0
GEN3 KOMEN
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
TRIAD
NUMERIC STOPC NPNTS=101 STAT MXITST=1
OUTPUT OPTIONS '%' TABLE 16 BLOCK 9 6
BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN
COMPUTE
STOP
"""


def _inputs(path):
    rows = []
    for j in range(NY + 1):
        row = []
        for i in range(NX + 1):
            x, y = i * DX, j * DX
            d = 20.0 - 18.5 * x / (NX * DX) - 4.0 * math.exp(-((x - 3500) ** 2 + (y - 1500) ** 2) / 600.0 ** 2)
            row.append(f"{d:.3f}")
        rows.append(" ".join(row))
    (path / "bottom.bot").write_text("\n".join(rows) + "\n")
    ux = [[0.6 * math.cos(0.5 * i - 0.1 * j) for i in range(3)] for j in range(3)]
    uy = [[0.4 * math.sin(-0.4 * i + 0.3 * j) for i in range(3)] for j in range(3)]
    (path / "cur.dat").write_text("".join(" ".join(f"{v:.3f}" for v in r) + "\n" for r in ux + uy))
    # the first wind field of a nonstationary file read as a stationary one:
    # the time line becomes the x-component at the first node, and every
    # other value moves one place
    (path / "wind.dat").write_text(
        "20260101.000000\n12.000 14.524 14.728\n14.524 14.728 12.423\n14.728 12.423 9.730\n"
        "4.000 3.081 1.168\n4.000 3.081 1.168\n4.000 3.081 1.168\n")


def test_unsolvable_sip_system_keeps_the_waves(tmp_path):
    _inputs(tmp_path)
    (tmp_path / "INPUT").write_text(DECK)
    result = subprocess.run([swan_executable()], cwd=tmp_path, capture_output=True, text=True, timeout=120)
    report = (tmp_path / "PRINT").read_text(errors="replace")
    assert result.returncode == 0, report[-2000:]
    values = [float(v) for v in (tmp_path / "hs.blk").read_text().split()]
    assert len(values) == (NX + 1) * (NY + 1)
    hs = [values[j * (NX + 1):(j + 1) * (NX + 1)] for j in range(NY + 1)]
    assert all(math.isfinite(v) for row in hs for v in row)
    # the waves come in from the west and cross the whole grid; with the
    # fault the southern row was zero
    lowest = min(min(row) for row in hs)
    assert lowest > 0.3, f"lowest Hs {lowest:.3f} m"
    assert max(max(row) for row in hs) < 5.0
