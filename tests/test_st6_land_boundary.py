"""ST6 wind input must run on wet points skipped by sweep 1 (BF-85).

In upstream SWAN 41.51, SOURCE decides whether to compute ST6 wind input
(SWIND0_NRL and SWIND_DBYB) from the sweep number and outer indices:
SWPDIR == 1, or (SWPDIR == 2 and IX == 1), or (SWPDIR == 3 and IY == 1),
or (SWPDIR == 4 and IX == MXC and IY == 1).

On a structured grid, SWOMPU skips a wet point in sweep 1 whenever either
upwind neighbour (IX-1, IY) or (IX, IY-1) is inactive land, or when sweep 1
has no active directional bins (IDTOT == 0). For any interior point
(IX > 1, IY > 1), later sweeps also evaluate that condition as false, so
MEMSINB stays zero (GENW == 0) on every iteration.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

from swan_executable import swan_executable


def _run_swan(work: Path, threads: int = 1) -> None:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    result = subprocess.run(
        [swan_executable()],
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr[-2000:]
    assert (work / "norm_end").is_file(), (work / "PRINT").read_text(errors="replace")[-2000:]


def _read_grid_block(path: Path, nx: int, ny: int) -> list[list[float]]:
    values = [float(tok) for tok in path.read_text(encoding="utf-8").split()]
    assert len(values) == nx * ny, f"expected {nx * ny} values in {path.name}, got {len(values)}"
    return [values[iy * nx : (iy + 1) * nx] for iy in range(ny)]


def _write_island_case(work: Path) -> tuple[int, int, list[tuple[int, int]]]:
    """41x41 regular grid (20 km x 20 km) with a central 11x11 land island."""
    nx, ny = 41, 41
    island_x = range(15, 26)  # 0-based -> 1-based IX = 16..26
    island_y = range(15, 26)  # 0-based -> 1-based IY = 16..26

    # IDLA=3 reads rows from south (iy=0) to north (iy=ny-1).
    bot_lines = []
    for iy in range(ny):
        row = [
            "-99.0" if (ix in island_x and iy in island_y) else "20.0"
            for ix in range(nx)
        ]
        bot_lines.append(" ".join(row))
    (work / "bottom.bot").write_text("\n".join(bot_lines) + "\n", encoding="utf-8")

    deck = """\
PROJECT 'ST6LAND' '001'
SET CARTESIAN
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN

CGRID REGULAR 0.0 0.0 0.0 20000.0 20000.0 40 40 &
      CIRCLE 36 0.05 1.0 24

INPGRID BOTTOM REGULAR 0.0 0.0 0.0 40 40 500.0 500.0 EXC -99.0
READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE

WIND 15.0 45.0
GEN3 ST6 4.7E-7 6.6E-6 4.0 4.0 UP HWANG VECTAU U10PROXY 28.0 AGROW
SSWELL ZIEGER
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
NUMERIC STOPC 0.005 0.01 0.005 98.0 STAT 25 0.01

BLOCK 'COMPGRID' NOHEAD 'hsig.blk' LAY 3 HSIGN
BLOCK 'COMPGRID' NOHEAD 'genw.blk' LAY 3 GENW
COMPUTE
STOP
"""
    (work / "INPUT").write_text(deck, encoding="utf-8")

    # The 22 wet points immediately north (iy=26, ix=15..25) and east
    # (ix=26, iy=15..25) of the island all have an inactive sweep-1 upwind
    # neighbour (KGRPNT(ix-1, iy) == 1 or KGRPNT(ix, iy-1) == 1) while
    # lying strictly in the interior (IX > 1, IY > 1).
    leeward = [(ix, 26) for ix in island_x] + [(26, iy) for iy in island_y]
    return nx, ny, leeward


def test_st6_wind_input_behind_island(tmp_path):
    work_1t = tmp_path / "island_1t"
    work_1t.mkdir()
    nx, ny, leeward = _write_island_case(work_1t)
    _run_swan(work_1t, threads=1)

    genw = _read_grid_block(work_1t / "genw.blk", nx, ny)
    hsig = _read_grid_block(work_1t / "hsig.blk", nx, ny)

    zero_leeward = [(ix, iy) for (ix, iy) in leeward if genw[iy][ix] <= 0.0]
    assert not zero_leeward, (
        f"ST6 wind input stayed zero at {len(zero_leeward)}/{len(leeward)} "
        f"wet points next to the island: {zero_leeward[:6]}"
    )
    for ix, iy in leeward:
        assert genw[iy][ix] > 1.0e-6, (ix, iy, genw[iy][ix])
        assert hsig[iy][ix] > 0.05, (ix, iy, hsig[iy][ix])

    # Output must stay byte-identical across OpenMP thread counts.
    work_4t = tmp_path / "island_4t"
    work_4t.mkdir()
    _write_island_case(work_4t)
    _run_swan(work_4t, threads=4)
    assert (work_1t / "hsig.blk").read_bytes() == (work_4t / "hsig.blk").read_bytes()
    assert (work_1t / "genw.blk").read_bytes() == (work_4t / "genw.blk").read_bytes()


def test_st6_wind_input_sector_without_sweep1_bins(tmp_path):
    """A directional sector entirely outside quadrant 1 skips sweep 1 everywhere."""
    work = tmp_path / "sector"
    work.mkdir()
    nx, ny = 11, 11
    deck = """\
PROJECT 'ST6SECT' '001'
SET CARTESIAN
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN

CGRID REGULAR 0.0 0.0 0.0 10000.0 10000.0 10 10 &
      SECTOR 100.0 170.0 14 0.05 1.0 20

INPGRID BOTTOM REGULAR 0.0 0.0 0.0 1 1 10000.0 10000.0
READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE

WIND 15.0 135.0
GEN3 ST6 4.7E-7 6.6E-6 4.0 4.0 UP HWANG VECTAU U10PROXY 28.0 AGROW
SSWELL ZIEGER
NUMERIC STOPC 0.005 0.01 0.005 98.0 STAT 15 0.01

BLOCK 'COMPGRID' NOHEAD 'hsig.blk' LAY 3 HSIGN
BLOCK 'COMPGRID' NOHEAD 'genw.blk' LAY 3 GENW
COMPUTE
STOP
"""
    (work / "bottom.bot").write_text("20.0 20.0\n20.0 20.0\n", encoding="utf-8")
    (work / "INPUT").write_text(deck, encoding="utf-8")
    _run_swan(work, threads=1)

    genw = _read_grid_block(work / "genw.blk", nx, ny)
    hsig = _read_grid_block(work / "hsig.blk", nx, ny)

    # Interior points (ix=1..nx-2, iy=1..ny-2) are never visited by sweep 1
    # because all spectral directions lie in sweep 2 (100..170 deg).
    for iy in range(1, ny - 1):
        for ix in range(1, nx - 1):
            assert genw[iy][ix] > 1.0e-6, f"interior ({ix},{iy}) GENW={genw[iy][ix]}"
            assert hsig[iy][ix] > 0.05, f"interior ({ix},{iy}) HSIGN={hsig[iy][ix]}"
