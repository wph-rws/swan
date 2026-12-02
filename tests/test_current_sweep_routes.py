"""Cases with a current on the cached sweep: whitecapping, refraction, bins."""

from __future__ import annotations

import shutil
from pathlib import Path

from test_speed_routes import SD, _run


CURRENT_DATA = (Path(__file__).resolve().parents[1] / "benchmarks" / "windows" /
                "decks" / "voordelta_nonstat_current" / "cur.dat")


def _run_with_current(work: Path, deck: str, threads: int = 1,
                      current_data: str | None = None) -> list[float]:
    work.mkdir(parents=True, exist_ok=True)
    if current_data is None:
        shutil.copy(CURRENT_DATA, work / "cur.dat")
    else:
        (work / "cur.dat").write_text(current_data)
    return _run(work, deck, threads)


def test_current_whitecapping_reads_this_points_directions(tmp_path: Path):
    physics = ("GEN3 WESTHUYSEN\n"
               "WCAPPING AB 5.0E-5 1.75E-3 CUR 0.8\n"
               "BREAKING CONSTANT 1.0 0.73\n"
               "FRICTION JONSWAP CONSTANT 0.038")
    deck = SD.stationary(physics=physics, extra=SD.CURRENT)
    one = _run_with_current(tmp_path / "one", deck)
    four = _run_with_current(tmp_path / "four", deck, 4)
    again = _run_with_current(tmp_path / "four_again", deck, 4)
    eight = _run_with_current(tmp_path / "eight", deck, 8)
    # With the directions of an earlier point this point is 0.7156 m, and
    # one and four threads differ.
    assert 0.62 < one[5839] < 0.63
    assert one == four == again == eight


def test_refraction_limiter_includes_current_shear(tmp_path: Path):
    deck = SD.stationary(extra=SD.CURRENT, numeric="NUMERIC REFRL 0.2 2.0")
    # The first current component rises eastward; the second is zero.
    shear = "0.0 0.8\n0.0 0.8\n0.0 0.0\n0.0 0.0\n"
    height = _run_with_current(tmp_path / "shear", deck, current_data=shear)
    # With the limiter on the depth term alone this point is 2.125 m. The
    # standard path gives 2.136 m.
    assert 2.13 < height[17504] < 2.14


def test_current_fast_sweep_fills_bin_mask(tmp_path: Path):
    deck = SD.nonstationary(extra=SD.CURRENT + "\nOFF FSHIFT\nOFF REFRAC",
                            minutes=10, every=5)
    one = _run_with_current(tmp_path / "one", deck)
    four = _run_with_current(tmp_path / "four", deck, 4)
    # With the bin flags of another point this point stays at 0.2642 m.
    assert one[46899] > 2.08
    assert one == four


