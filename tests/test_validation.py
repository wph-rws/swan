"""The validation suite against measurements must stay honest at every commit.

Running the cases costs downloads and SWAN runs, so that half sits behind
``SWAN_VALIDATION=1`` and is run on purpose (before a release, or for a
change that is meant to change the physics). The static half runs here at
every commit: the manifests and baselines must be complete, and the pieces
that turn spectra into scores and scores into a verdict must do what they
say. A broken runner must not be found only on the day someone needs it.
"""

from __future__ import annotations

import copy
import importlib.util
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPOSITORY = Path(__file__).resolve().parent.parent
SCRIPT = REPOSITORY / "scripts" / "validate.py"

spec = importlib.util.spec_from_file_location("validate", SCRIPT)
validate = importlib.util.module_from_spec(spec)
sys.modules["validate"] = validate
spec.loader.exec_module(validate)


def cases():
    return sorted(validate.CASES.glob("*.json"))


def test_every_case_and_baseline_is_consistent():
    completed = subprocess.run([sys.executable, str(SCRIPT), "--check-only"], capture_output=True, text=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr


@pytest.mark.parametrize("path", cases(), ids=lambda p: p.stem)
def test_every_case_has_a_baseline(path):
    """Without a baseline only the coarse limits guard a case, not a regression."""
    case = validate.load_case(path)
    baseline = validate.load_baseline(case["name"])
    assert baseline is not None, f"validation/baselines/{case['name']}.json is missing"
    validate.check_baseline(case, baseline)


def _haringvliet():
    return json.loads((validate.CASES / "haringvliet.json").read_text())


@pytest.mark.parametrize("change, message", [
    (lambda c: c["source"].pop("sha256"), "sha256"),
    (lambda c: c["stations"][1].update(point=1), "share an output point"),
    (lambda c: c["runs"][0]["observations"].update(nowhere=["x.dat"]), "unknown stations"),
    (lambda c: [s.update(role="boundary") for s in c["stations"]], "no station is scored"),
    (lambda c: c["acceptance"]["Hm0"].pop("regression_tol"), "regression_tol"),
    (lambda c: c.update(observation_format="mystery"), "observation_format"),
])
def test_a_manifest_that_cannot_give_a_verdict_is_refused(change, message):
    case = _haringvliet()
    change(case)
    with pytest.raises(validate.ManifestError, match=message):
        validate.check_case(case, "haringvliet")


def test_a_baseline_without_its_commit_is_refused():
    case = _haringvliet()
    baseline = copy.deepcopy(validate.load_baseline("haringvliet"))
    baseline["measured"]["commit"] = ""
    with pytest.raises(validate.ManifestError, match="commit"):
        validate.check_baseline(case, baseline)


def test_moments_of_a_flat_spectrum_are_exact():
    """E = 1 m2/Hz on 0.1-0.3 Hz: m0 = 0.2, m1 = 0.04, m-1 = ln 3."""
    spectrum = [(0.05 + 0.01 * k, 1.0) for k in range(31)]  # 0.05 .. 0.35 Hz
    m = validate.moments(spectrum, (0.1, 0.3))
    assert m["m0"] == pytest.approx(0.2, rel=1e-12)
    assert m["m1"] == pytest.approx(0.04, rel=1e-12)
    assert m["m-1"] == pytest.approx(math.log(3.0), rel=2e-3)  # trapezium on 1/f


def test_band_edges_between_frequencies_are_interpolated():
    """A band edge between two grid frequencies still counts the part inside the band."""
    spectrum = [(0.0, 0.0), (1.0, 1.0)]
    m = validate.moments(spectrum, (0.5, 1.0))
    assert m["m0"] == pytest.approx(0.375)


def test_scores_skip_pairs_without_data():
    s = validate.scores([(1.0, 1.5), (2.0, 1.5), (math.nan, 1.0)])
    assert s["n"] == 2
    assert s["bias"] == pytest.approx(0.0)
    assert s["rmse"] == pytest.approx(0.5)
    assert s["si"] == pytest.approx(0.5 / 1.5)


def test_verdict_guards_against_regression_and_the_coarse_limits():
    case = _haringvliet()
    baseline = validate.load_baseline("haringvliet")
    recorded = baseline["versions"][baseline["subject"]]["scores"]
    same = copy.deepcopy(recorded)
    assert validate.verdict(case, same, baseline) == []
    worse = copy.deepcopy(recorded)
    worse["Hm0"]["rmse"] += 2 * case["acceptance"]["Hm0"]["regression_tol"]
    assert any("worse than the baseline" in r for r in validate.verdict(case, worse, baseline))
    biased = copy.deepcopy(recorded)
    biased["Tm01"]["bias"] = 2 * case["acceptance"]["Tm01"]["bias_max"]
    assert any("bias" in r for r in validate.verdict(case, biased, baseline))
    empty = copy.deepcopy(recorded)
    empty["Hm0"] = {"n": 0}
    assert any("no pairs" in r for r in validate.verdict(case, empty, baseline))


def test_deck_gets_the_spectral_output_before_compute():
    deck = "PROJ 'x' 'y'\nGEN3 DRAG WU\nPOINTS 'B' FILE 'p.loc'\nCOMPUTE\nSTOP\n"
    used = set()
    text = validate.prepare_deck(deck, [[r"^GEN3 DRAG WU\s*$", "GEN3"]], used)
    lines = text.splitlines()
    assert lines.index(f"SPEC 'VALPT' SPEC1D '{validate.SPECTRUM_FILE}'") < lines.index("COMPUTE")
    assert "GEN3" in lines and "GEN3 DRAG WU" not in lines
    assert used == {r"^GEN3 DRAG WU\s*$"}
    with pytest.raises(RuntimeError, match="COMPUTE"):
        validate.prepare_deck("PROJ 'x'\nSTOP\n", [])


def test_a_shipped_norm_end_cannot_pass_a_failed_run(tmp_path):
    """Case archives ship the norm_end of the run that made them; it must go first."""
    (tmp_path / "deck.swn").write_text("PROJ 'x'\nCOMPUTE\nSTOP\n")
    (tmp_path / "p.loc").write_text("0 0\n")
    (tmp_path / "norm_end").write_text("")
    (tmp_path / validate.SPECTRUM_FILE).write_text("")
    fails = tmp_path / "fails.sh"
    fails.write_text("#!/bin/sh\nexit 0\n")
    fails.chmod(0o755)
    outcome = validate.run_swan(str(fails), tmp_path, "deck.swn", "p.loc", [], 30, set())
    assert not outcome["ok"]
    assert "no norm_end" in outcome["why"]


def test_spec1d_reader(tmp_path):
    path = tmp_path / "a.sp1"
    path.write_text(
        "SWAN   1\n$ x\nLOCATIONS\n     2\n 0 0\n 1 1\nAFREQ\n     2\n 0.1\n 0.2\n"
        "QUANT\n     1\nVaDens\nm2/Hz\n   -0.9900E+02\n"
        "LOCATION     1\n  0.5E+00\n  0.25E+00\nNODATA\n")
    spectra = validate.read_spec1d(path)
    assert spectra[0] == [(0.1, 0.5), (0.2, 0.25)]
    assert spectra[1] is None


def test_spec1d_reader_takes_an_empty_bin_as_zero(tmp_path):
    """SWAN marks a frequency without energy with the exception value. A dry
    point gets NODATA; a LOCATION with the exception value in every bin is a
    wet point without waves, so its spectrum is zero, not missing."""
    path = tmp_path / "a.sp1"
    path.write_text(
        "SWAN   1\n$ x\nLOCATIONS\n     3\n 0 0\n 1 1\n 2 2\nAFREQ\n     2\n 0.1\n 0.2\n"
        "QUANT\n     1\nVaDens\nm2/Hz\n   -0.9900E+02\n"
        "LOCATION     1\n  -0.99E+02\n  0.25E+00\nLOCATION     2\n  -0.99E+02\n  -0.99E+02\nNODATA\n")
    spectra = validate.read_spec1d(path)
    assert spectra[0] == [(0.1, 0.0), (0.2, 0.25)]
    assert spectra[1] == [(0.1, 0.0), (0.2, 0.0)]
    assert spectra[2] is None


def test_a_spectrum_without_energy_has_zero_height_and_no_periods():
    p = validate.parameters([(0.1, 0.0), (0.2, 0.0)], (0.05, 0.3))
    assert p["Hm0"] == 0.0
    assert math.isnan(p["Tm01"]) and math.isnan(p["Tm-1,0"])
    s = validate.scores([(p["Tm01"], 5.0), (6.0, 5.0)])
    assert s["n"] == 1  # an undefined period is left out, not scored


def test_a_label_given_twice_is_refused(tmp_path):
    exe = tmp_path / "swan.exe"
    exe.write_text("")
    completed = subprocess.run([sys.executable, str(SCRIPT), "--swan", f"a={exe}", "--swan", f"a={exe}",
                                "--case", "haringvliet", "--work-directory", str(tmp_path / "w")],
                               capture_output=True, text=True)
    assert completed.returncode == 2, completed.stdout
    assert "given twice" in completed.stdout


def test_missing_packages_skip_the_case_before_any_download(tmp_path):
    case = _haringvliet()
    case["requires"] = ["no_such_module_for_swan_validation"]
    result = validate.run_case(case, [("fork", "unused")], tmp_path / "cache", tmp_path / "work", 1.0)
    assert result["status"] == "SKIPPED"
    assert "pip install no_such_module_for_swan_validation" in result["why"]
    assert not (tmp_path / "cache").exists()


def test_the_input_cache_follows_the_contents_of_the_sources(tmp_path):
    """A changed committed extract or a changed manifest must not reuse old prepared input."""
    extract = tmp_path / "extract.txt"
    extract.write_text("one")
    script = tmp_path / "prepare.py"
    script.write_text("import shutil, sys\nshutil.copytree(sys.argv[1], sys.argv[2])\n")
    case = {"name": "c", "source": [{"type": "local", "environment": "SWAN_TEST_EXTRACT", "path": "extract.txt"}],
            "prepare": str(script)}
    env = dict(os.environ)
    os.environ["SWAN_TEST_EXTRACT"] = str(tmp_path)
    try:
        first = validate.case_data(case, tmp_path / "cache")
        extract.write_text("two")
        second = validate.case_data(case, tmp_path / "cache")
        case["runs"] = []
        third = validate.case_data(case, tmp_path / "cache")
    finally:
        os.environ.clear(); os.environ.update(env)
    assert len({first, second, third}) == 3
    assert (second / "extract.txt").read_text() == "two"



@pytest.mark.skipif(os.environ.get("SWAN_VALIDATION") != "1",
                    reason="runs SWAN against measurements; set SWAN_VALIDATION=1 to run it")
def test_measured_validation(tmp_path):
    from swan_executable import swan_executable
    completed = subprocess.run(
        [sys.executable, str(SCRIPT), "--swan", f"fork={swan_executable()}",
         "--work-directory", str(tmp_path), "--require-all"],
        capture_output=True, text=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr


def test_a_spectrum_outside_the_band_is_no_data_not_calm():
    p = validate.parameters([(0.6, 1.0), (0.8, 1.0)], (0.05, 0.3))
    assert all(math.isnan(v) for v in p.values())
    assert validate.parameters([(0.1, 0.0), (0.2, 0.0)], (0.05, 0.3))["Hm0"] == 0.0


def test_the_cache_key_follows_links_and_names(tmp_path):
    """A file behind a symbolic link, and the name of a single file, are part of the key."""
    real = tmp_path / "real"
    real.mkdir()
    (real / "deck.swn").write_text("one")
    source = tmp_path / "source"
    source.mkdir()
    (source / "linked").symlink_to(real, target_is_directory=True)
    before = validate.content_key(source)
    (real / "deck.swn").write_text("two")
    assert validate.content_key(source) != before
    (tmp_path / "one.swn").write_text("same")
    (tmp_path / "two.swn").write_text("same")
    assert validate.content_key(tmp_path / "one.swn") != validate.content_key(tmp_path / "two.swn")


def test_requires_takes_module_names_only():
    case = _haringvliet()
    case["requires"] = ["numpy; import os"]
    with pytest.raises(validate.ManifestError, match="module names"):
        validate.check_case(case, "haringvliet")


def test_missing_packages_advise_a_virtual_environment(tmp_path):
    case = _haringvliet()
    case["requires"] = ["no_such_module_for_swan_validation"]
    why = validate.run_case(case, [("fork", "unused")], tmp_path / "cache", tmp_path / "work", 1.0)["why"]
    assert "python3 -m venv" in why and "isolated mode" in why
