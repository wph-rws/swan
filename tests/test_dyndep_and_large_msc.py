"""Regression tests for MSC > 256 in SOLMAT_KERNEL and DYNDEP sweep-cache reuse.

1. SOLMAT_KERNEL with MSC = 257 and refraction: the stationary sweep cache only
   populates off-diagonals up to IS_REFR_MAX, so SOLMAT_KERNEL must stay on its
   SAME_RANGE path (which solves IS > IS_REFR_MAX diagonally) for any MSC, not
   fall back to the general branch that reads uninitialised off-diagonals.
2. Multi-step DYNDEP sweep-cache reuse: SWCOMP retains the sweep cache across
   nonstationary dynamic-depth time steps (ICUR=0, IMUD=0) and refreshes the
   depth-dependent entries in SWP_CACHE_REFRESH_IN_PARALLEL, including single-
   iteration steps (MXITNS=1) and wetting/drying transitions under BSBT and S&L.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import numpy as np

from swan_executable import swan_executable


def _run_swan(directory: Path, threads: int) -> Path:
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
    assert not (directory / "Errfile").exists(), (
        (directory / "Errfile").read_text(errors="replace")
    )
    return directory


def _write_msc257(directory: Path, test_point: bool) -> None:
    directory.mkdir()
    nx, ny = 20, 20
    bot = "\n".join(
        " ".join(f"{max(2.0, 20.0 - 1.2 * i):.2f}" for i in range(nx + 1))
        for _ in range(ny + 1)
    ) + "\n"
    (directory / "bot.dat").write_text(bot)
    test = "TEST 1 0 POINTS XY 1000. 1000. S1D 'test.spc'\n" if test_point else ""
    (directory / "INPUT").write_text(
        f"""PROJECT 'MSC257' '01'
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0. 0. 0. 2000. 2000. {nx} {ny} CIRCLE 36 0.05 1.0 256
INPGRID BOTTOM REGULAR 0. 0. 0. {nx} {ny} 100. 100.
READINP BOTTOM 1. 'bot.dat' 3 0 FREE
WIND 12. 270.
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 2.0 8.0 270. 20.
GEN3 KOMEN
BREAKING CONSTANT 1.0 0.73
FRICTION JONSWAP CONSTANT 0.038
BLOCK 'COMPGRID' NOHEAD 'hs.blk' LAYOUT 3 HSIGN
{test}COMPUTE
STOP
"""
    )


def test_solmat_large_msc_257(tmp_path):
    _write_msc257(tmp_path / "cached-1", False)
    _write_msc257(tmp_path / "cached-4a", False)
    _write_msc257(tmp_path / "cached-4b", False)
    _write_msc257(tmp_path / "uncached-1", True)

    _run_swan(tmp_path / "cached-1", 1)
    _run_swan(tmp_path / "cached-4a", 4)
    _run_swan(tmp_path / "cached-4b", 4)
    _run_swan(tmp_path / "uncached-1", 1)

    c1 = (tmp_path / "cached-1" / "hs.blk").read_bytes()
    c4a = (tmp_path / "cached-4a" / "hs.blk").read_bytes()
    c4b = (tmp_path / "cached-4b" / "hs.blk").read_bytes()
    u1 = (tmp_path / "uncached-1" / "hs.blk").read_bytes()

    assert c1 == c4a == c4b, "MSC=257 output varies across threads or repeated runs"
    a = np.fromstring(c1.decode(), sep=" ")
    b = np.fromstring(u1.decode(), sep=" ")
    assert a.size == b.size and a.size > 0
    max_diff = float(np.max(np.abs(a - b)))
    # BLOCK LAYOUT 3 quantises Hs near 2 m in 1 mm steps (0.001 m).
    assert max_diff <= 1.1e-3, f"MSC=257 cached vs uncached Hs differs by {max_diff:.6f} m"


def _write_dyndep(directory: Path, prop: str, mxitns: int, dt_min: int, test_point: bool) -> None:
    directory.mkdir()
    nx, ny = 16, 16
    bot = "\n".join(
        " ".join(f"{max(-0.5, 4.0 - 0.30 * i):.2f}" for i in range(nx + 1))
        for _ in range(ny + 1)
    ) + "\n"
    (directory / "bot.dat").write_text(bot)
    wlev = "\n".join(
        f"{lv:.2f} {lv:.2f}\n{lv:.2f} {lv:.2f}" for lv in (0.0, 1.0, -0.5, 0.8, 0.2)
    ) + "\n"
    (directory / "wlev.dat").write_text(wlev)
    end_min = 4 * dt_min
    test = "TEST 1 0 POINTS XY 800. 800. S1D 'test.spc'\n" if test_point else ""
    (directory / "INPUT").write_text(
        f"""PROJECT 'DYNDEP' '01'
MODE NONSTATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0. 0. 0. 1600. 1600. {nx} {ny} CIRCLE 36 0.05 1.0 24
INPGRID BOTTOM REGULAR 0. 0. 0. {nx} {ny} 100. 100.
READINP BOTTOM 1. 'bot.dat' 3 0 FREE
INPGRID WLEV REGULAR 0. 0. 0. 1 1 1600. 1600. NONSTATIONARY 20250101.000000 {dt_min} MIN 20250101.00{end_min:02d}00
READINP WLEV 1. 'wlev.dat' 3 0 0 FREE
WIND 12. 270.
BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR DEGREES
BOUNDSPEC SIDE WEST CONSTANT PAR 1.0 6.0 270. 20.
GEN3 KOMEN
BREAKING CONSTANT 1.0 0.73
{prop}
NUMERIC STOPC DABS=0.005 DREL=0.01 CURVAT=0.005 NPNTS=99.5 NONSTAT MXITNS={mxitns}
BLOCK 'COMPGRID' NOHEAD 'hs.blk' LAYOUT 3 HSIGN OUTPUT 20250101.000000 {dt_min} MIN
{test}COMPUTE NONSTAT 20250101.000000 {dt_min} MIN 20250101.00{end_min:02d}00
STOP
"""
    )


def test_dyndep_sweep_cache_reuse_bsbt_and_sl(tmp_path):
    for name, prop, mxitns, dt_min in [
        ("bsbt_1it", "PROP BSBT", 1, 10),
        ("sl_3it", "", 3, 1),
    ]:
        _write_dyndep(tmp_path / f"{name}_c1", prop, mxitns, dt_min, False)
        _write_dyndep(tmp_path / f"{name}_c4", prop, mxitns, dt_min, False)
        _write_dyndep(tmp_path / f"{name}_u1", prop, mxitns, dt_min, True)

        _run_swan(tmp_path / f"{name}_c1", 1)
        _run_swan(tmp_path / f"{name}_c4", 4)
        _run_swan(tmp_path / f"{name}_u1", 1)

        c1 = (tmp_path / f"{name}_c1" / "hs.blk").read_bytes()
        c4 = (tmp_path / f"{name}_c4" / "hs.blk").read_bytes()
        u1 = (tmp_path / f"{name}_u1" / "hs.blk").read_bytes()

        assert c1 == c4, f"{name}: cached DYNDEP run differs between 1 and 4 threads"
        a = np.fromstring(c1.decode(), sep=" ")
        b = np.fromstring(u1.decode(), sep=" ")
        assert a.size == b.size and a.size > 0
        max_diff = float(np.max(np.abs(a - b)))
        # BLOCK LAYOUT 3 quantises Hs in 1 mm steps (0.001 m).
        assert max_diff <= 1.1e-3, f"{name}: cached vs uncached Hs differs by {max_diff:.6f} m"
