"""Unit and negative tests for the current-gradient runner."""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import pytest


def _load_runner() -> object:
    # Import by location under a unique module name, as in test_shoaling.py:
    # several runners are called `run.py`.
    path = (Path(__file__).resolve().parent.parent / "examples"
            / "current_gradient" / "run.py")
    spec = importlib.util.spec_from_file_location("current_gradient_run", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["current_gradient_run"] = module
    spec.loader.exec_module(module)
    return module


_run = _load_runner()


def test_dispersion_and_group_velocity_limits():
    k = _run.wave_number(2.0 * math.pi / 6.0)
    assert _run.relative_frequency(k) == pytest.approx(2.0 * math.pi / 6.0)
    deep = _run.wave_number(2.0 * math.pi)          # 1 Hz in 10 m is deep water
    assert _run.group_velocity(deep) == pytest.approx(
        0.5 * _run.GRAVITY / (2.0 * math.pi), rel=1.0e-6)


def test_current_profile():
    assert _run.current(500.0, -0.5) == 0.0
    assert _run.current(2500.0, -0.5) == pytest.approx(-0.25)
    assert _run.current(4500.0, -0.5) == -0.5


def test_theory_without_current_changes_nothing():
    for hs, period in _run.expected_ratios(0.0):
        assert hs == pytest.approx(1.0, abs=1.0e-12)
        assert period == pytest.approx(1.0, abs=1.0e-12)


def test_theory_has_the_right_sign():
    # An opposing current shortens and steepens the waves, a following
    # current lengthens and flattens them.
    opposing = _run.expected_ratios(-0.5)[-1]
    following = _run.expected_ratios(0.5)[-1]
    assert opposing[0] > 1.1 and opposing[1] < 0.9
    assert following[0] < 0.9 and following[1] > 1.05


def _write_synthetic_case(directory: Path, speed: float,
                          scale: list[float]) -> None:
    """A table and a 1D spectral file whose spectrum at point i is scaled."""
    rows = "\n".join(
        f"{x:.1f} 5000.0 10.0 {_run.current(x, speed):.6f} 0.0"
        for x in _run.POINTS_X)
    (directory / "transect.tbl").write_text(rows + "\n")
    frequencies = [0.1, 0.2, 0.4]
    lines = ["SWAN   1", "LOCATIONS", f"{len(_run.POINTS_X)}"]
    lines += [f"{x} 5000." for x in _run.POINTS_X]
    lines += ["RFREQ", f"{len(frequencies)}"] + [f"{f}" for f in frequencies]
    lines += ["QUANT", "3", "VaDens", "m2/Hz", "-0.99E+02"]
    for factor in scale:
        lines.append("LOCATION     1")
        lines += [f"{factor * value:.6E} 270.0 10.0" for value in (1.0, 2.0, 1.0)]
    (directory / "transect.sp1").write_text("\n".join(lines) + "\n")
    (directory / "PRINT").write_text(
        " accuracy OK in 100.00 % of wet grid points ( 99.50 % required)\n")


def test_moments_ignore_exception_values(tmp_path: Path):
    _write_synthetic_case(tmp_path, 0.0, [1.0, 1.0, 1.0, 1.0])
    text = (tmp_path / "transect.sp1").read_text().replace(
        "1.000000E+00 270.0", "-0.99E+02 270.0", 1)
    (tmp_path / "transect.sp1").write_text(text)
    moments = _run.read_moments(tmp_path / "transect.sp1")
    assert moments[0][0] < moments[1][0]


def test_check_case_green_without_current(tmp_path: Path):
    _write_synthetic_case(tmp_path, 0.0, [1.0, 1.0, 1.0, 1.0])
    _run.check_case(tmp_path, 0.0, None)


def test_check_case_red_when_hs_changes_without_current(tmp_path: Path):
    _write_synthetic_case(tmp_path, 0.0, [1.0, 1.0, 1.0, 1.1])
    with pytest.raises(RuntimeError, match="not constant"):
        _run.check_case(tmp_path, 0.0, None)


def test_check_case_red_against_theory(tmp_path: Path):
    # A spectrum that does not change on an opposing current fails on Hs.
    _write_synthetic_case(tmp_path, -0.5, [1.0, 1.0, 1.0, 1.0])
    expected = [(1.0, 1.0), (1.05, 0.95), (1.10, 0.9), (1.17, 0.86)]
    with pytest.raises(RuntimeError, match="Hs ratio"):
        _run.check_case(tmp_path, -0.5, expected)


def test_check_case_red_on_wrong_current_orientation(tmp_path: Path):
    _write_synthetic_case(tmp_path, 0.5, [1.0, 1.0, 1.0, 1.0])
    with pytest.raises(RuntimeError, match="orientation"):
        _run.check_case(tmp_path, -0.5, None)


def test_check_case_red_without_convergence(tmp_path: Path):
    _write_synthetic_case(tmp_path, 0.0, [1.0, 1.0, 1.0, 1.0])
    (tmp_path / "PRINT").write_text("no history here\n")
    with pytest.raises(RuntimeError, match="convergence history"):
        _run.check_case(tmp_path, 0.0, None)
