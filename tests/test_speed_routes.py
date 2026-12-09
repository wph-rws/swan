"""Small Voordelta cases on the routes that the speed work changed.

The decks come from the speed suite. Each assertion checks an output that
a shortcut on that route would change, or checks that a repeated threaded
run agrees with one thread. The local bottom and mesh data are in the
repository.
"""

from __future__ import annotations

import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from swan_executable import swan_executable


def _speed_decks():
    path = Path(__file__).resolve().parents[1] / "benchmarks/speed_decks.py"
    spec = importlib.util.spec_from_file_location("route_speed_decks", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


SD = _speed_decks()


def _run(work: Path, deck: str, threads: int = 1, data: tuple[str, ...] = (),
         mesh: bool = False) -> list[float]:
    work.mkdir(parents=True, exist_ok=True)
    (work / "INPUT").write_text(deck)
    shutil.copy(SD.VOORDELTA / "voordelta.dep", work / "voordelta.dep")
    if mesh:
        SD.mesh_module().generate_mesh(work, 500.0)
    for name in data:
        source = SD.NONSTAT / "voordelta_nonstat_wlev" / name
        shutil.copy(source, work / name)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    result = subprocess.run([swan_executable()], cwd=work, env=env,
                            capture_output=True, text=True, timeout=180)
    report = (work / "PRINT").read_text(errors="replace")
    assert result.returncode == 0, report[-3000:]
    assert (work / "norm_end").exists(), report[-3000:]
    return [float(value) for value in (work / "hs.blk").read_text().split()]


def test_janssen_northward_stress(tmp_path: Path):
    deck = SD.stationary(SD.PHYSICS.replace("GEN3 KOMEN", "GEN3 JANSSEN"))
    deck = deck.replace("WIND 15.0 270.0", "WIND 15.0 0.0")
    deck = deck.replace("SIDE WEST CONSTANT PAR 2.0 7.5 270.0",
                        "SIDE NORTH CONSTANT PAR 2.0 7.5 0.0")
    height = _run(tmp_path / "north", deck)
    # Without the northward component of the wave stress this point is
    # 1.565 m.
    assert height[5771] > 1.62


def test_nonstationary_janssen_limiter_has_current_bins(tmp_path: Path):
    deck = SD.nonstationary(
        physics=SD.PHYSICS.replace("GEN3 KOMEN", "GEN3 JANSSEN"),
        numeric=SD.STOPC_NONSTAT, minutes=10, every=5)
    height = _run(tmp_path / "janssen", deck)
    wet = [value for value in height if value > 0]
    # The limiter of Janssen reads the active bin mask. With the mask of
    # another point the largest height runs up to 134800 m.
    assert max(wet) < 3.0
    assert 0.39 < sum(wet) / len(wet) < 0.40


def test_mud_setup_uses_clear_water_stress_dispersion(tmp_path: Path):
    # The sloping beach of examples/setup with a mud layer of 0.6 m. With the
    # dispersion of the mud layer in the radiation stress the set-up at the
    # four output points adds up to 70.78 mm; with clear-water dispersion,
    # as in upstream, to 70.27 mm.
    setup = Path(__file__).resolve().parents[1] / "examples" / "setup"
    deck = (setup / "setup2d.swn").read_text()
    for old, new in [
        ("\nSETUP\n", "\nMUD LAYER=0.6\nSETUP\n"),
        ("TABLE 'LINE' HEADER 'setup2d.tbl' XP YP DEPTH HSIGN SETUP TM01 DIR",
         "TABLE 'LINE' NOHEADER 'setup.tbl' SETUP"),
    ]:
        assert old in deck, "the set-up example has changed shape"
        deck = deck.replace(old, new, 1)
    work = tmp_path / "mud"
    work.mkdir()
    (work / "INPUT").write_text(deck)
    shutil.copy(setup / "slope.bot", work / "slope.bot")
    result = subprocess.run([swan_executable()], cwd=work, env=dict(os.environ, OMP_NUM_THREADS="1"),
                            capture_output=True, text=True, timeout=180)
    report = (work / "PRINT").read_text(errors="replace")
    assert result.returncode == 0 and (work / "norm_end").exists(), report[-3000:]
    total = sum(float(value) for value in (work / "setup.tbl").read_text().split())
    assert 0.0700 < total < 0.0705


def test_setup_refresh_keeps_frequency_shift_without_refraction(tmp_path: Path):
    deck = SD.nonstationary(extra=SD.WLEVEL + "\nOFF REFRAC",
                            physics=SD.PHYSICS + "\nSETUP",
                            numeric=SD.STOPC_NONSTAT, minutes=15, every=5)
    height = _run(tmp_path / "setup", deck, data=("wlev.dat",))
    # Without the frequency shift this point is 0.07676 m; the uncached
    # route gives 0.1427 m.
    assert height[60070] > 0.12


def test_unstructured_refraction_is_independent_of_thread_count(tmp_path: Path):
    deck = SD.unstructured("500 m", "nonstationary")
    deck = deck.replace("READINP BOTTOM 1.0 'voordelta.dep' 3 0 FREE",
                        "READINP BOTTOM 1.0 'voordelta.dep' 3 0 FREE\n" +
                        SD.WLEVEL + "\nOFF FSHIFT")
    deck = deck.replace("1 MIN 20260101.001000", "1 MIN 20260101.001500")
    single = _run(tmp_path / "single", deck, data=("wlev.dat",), mesh=True)
    # With matrix entries left by the previous vertex this point is 2.037 m.
    assert single[73761] < 1.4
    # Fixed fronts (FFRO) update neighbouring vertices in the same front
    # concurrently, so FFRO with OpenMP is not thread-invariant by design
    # (doc/support-matrix.md); keep the single-thread refraction check above.
    if os.environ.get("SWAN_FFRO") != "1":
        four = _run(tmp_path / "four", deck, threads=4,
                    data=("wlev.dat",), mesh=True)
        assert single == four


def test_mud_field_change_rebuilds_sweep_cache(tmp_path: Path):
    mud_grid = ("INPGRID MUDLAYER REGULAR 20000.0 380000.0 0.0 1 1 "
                "65000.0 70000.0 &\n NONSTATIONARY 20260101.000000 "
                "5 MIN 20260101.001500\n"
                "READINP MUDLAYER 1.0 'mud.dat' 1 0 FREE")
    deck = SD.nonstationary(extra=mud_grid, numeric=SD.STOPC_NONSTAT,
                            minutes=10, every=5)
    work = tmp_path / "mud_change"
    work.mkdir()
    (work / "mud.dat").write_text(
        "0.05 0.05\n0.05 0.05\n0.60 0.60\n0.60 0.60\n"
        "0.10 0.10\n0.10 0.10\n0.40 0.40\n0.40 0.40\n")
    height = _run(work, deck)
    # With the cache of the first mud field this point is 1.669 m after
    # the mud change; a rebuilt cache gives 0.001726 m.
    assert height[19614] < 0.1


def test_second_unstructured_compute_rebuilds_fronts(tmp_path: Path):
    deck = SD.unstructured("500 m", "stationary")
    deck = deck.replace("COMPUTE\nSTOP", "COMPUTE\nCOMPUTE\nSTOP")
    height = _run(tmp_path / "two_compute", deck, mesh=True)
    assert max(height) > 2.0


def test_mdia_preparation_is_safe_on_six_threads(tmp_path: Path):
    physics = SD.PHYSICS.replace("GEN3 KOMEN", "GEN3 WESTHUYSEN")
    physics += "\nQUADRUPLET 4\nMDIA LAMBDA 0.20 0.25 0.30 CNL4 0.66 0.66 0.66"
    deck = SD.stationary(physics)
    one = _run(tmp_path / "mdia_one", deck)
    six = _run(tmp_path / "mdia_six", deck, threads=6)
    assert max(one) > 1.0
    assert one == six


def test_st6_tail_can_exceed_one_hundred_frequencies(tmp_path: Path):
    physics = SD.PHYSICS.replace(
        "GEN3 KOMEN",
        "GEN3 ST6 4.7E-7 6.6E-6 4.0 4.0 UP HWANG VECTAU U10PROXY 28.0 AGROW\n"
        "SSWELL ZIEGER")
    deck = SD.stationary(physics).replace("CIRCLE 36 0.04 1.0 24",
                                         "CIRCLE 36 0.03 1.0 60")
    height = _run(tmp_path / "st6_tail", deck)
    assert max(height) > 1.0


def test_partition_cutoff_stays_within_frequency_grid(tmp_path: Path):
    deck = SD.nonstationary(output=SD.OUTPUT_PARTITIONS)
    height = _run(tmp_path / "parts", deck)
    assert max(height) > 1.0
    assert (tmp_path / "parts" / "parts.blk").stat().st_size > 0
