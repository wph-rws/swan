"""Tests for targeted gate selection: the right gates, never silently none."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
from select_gates import select_gates  # noqa: E402


def test_physics_source_skips_mpi():
    sel = select_gates(["src/swan_physics_selection.f90"])
    assert set(sel) == {"serial", "openmp", "strict", "pytest", "upstream_delta"}


def test_source_that_calls_the_parallel_layer_requires_mpi():
    """The name says nothing about MPI, the reductions in it do (BF-68)."""
    for path in ("src/swan_frequency_range.f90", "src/swan_stop_extrapolation.f90",
                 "src/swanser.f90", "src/swanout1.f90"):
        assert "mpi" in select_gates([path]), path
    assert "mpi" not in select_gates(["src/SwanCheckGrid.f90"])


def test_mpi_source_requires_mpi():
    sel = select_gates(["src/SwanParallel.f90"])
    assert "mpi" in sel and "strict" in sel


ALL_GATES = {"serial", "openmp", "mpi", "strict", "pytest", "upstream_delta"}


def test_metis_requires_everything():
    assert set(select_gates(["src/swan_metis_interface.f90"])) == ALL_GATES


@pytest.mark.parametrize("path", ["CMakeLists.txt", "src/CMakeLists.txt",
                                  "cmake/FindMETIS.cmake"])
def test_cmake_requires_everything(path):
    # Tested on its own: together with a Metis path it went unnoticed that
    # CMakeLists.txt itself did not select MPI.
    assert set(select_gates([path])) == ALL_GATES


def test_deck_change_skips_mpi_and_strict():
    sel = select_gates(["examples/nonlinear_interactions/sources/src_nobreak.swn"])
    assert set(sel) == {"serial", "openmp", "pytest", "upstream_delta"}


def test_delta_manifest_requires_only_the_delta_gate():
    """The manifest lives under doc/, but it is data for a gate, not prose."""
    sel = select_gates(["doc/upstream-delta.json"])
    assert set(sel) == {"pytest", "upstream_delta"}


def test_delta_script_requires_the_delta_gate():
    sel = select_gates(["scripts/upstream_delta.py"])
    assert set(sel) == {"pytest", "upstream_delta"}


def test_validation_suite_requires_only_pytest():
    """The measured validation is run on purpose; its static check is in pytest."""
    sel = select_gates(["validation/cases/haringvliet.json", "validation/baselines/haringvliet.json",
                        "scripts/validate.py", "tests/test_validation.py"])
    assert set(sel) == {"pytest"}


@pytest.mark.parametrize("path", ["doc/upstream-map.json", "scripts/upstream_map.py",
                                  "tests/test_upstream_map.py"])
def test_upstream_map_requires_only_pytest(path):
    """The map is checked by pytest; it does not change a build or a result."""
    assert set(select_gates([path])) == {"pytest"}


def test_switch_manifest_is_ctest_data():
    """The switch manifest is also read by the upstream map, but CTest checks
    the build options against it, so a change needs the builds as well."""
    assert set(select_gates(["doc/switch-manifest.json"])) == {"serial", "openmp", "pytest"}


def test_docs_only_give_an_empty_selection():
    assert select_gates(["doc/modern-fortran.md", "AGENTS.md"]) == {}


def test_linter_configuration_needs_no_gate():
    assert select_gates(["fortitude.toml"]) == {}


def test_unknown_path_is_fail_safe():
    sel = select_gates(["entirely/new/thing.xyz"])
    assert set(sel) == {"serial", "openmp", "mpi", "strict", "pytest", "upstream_delta"}


def test_strict_register_asks_only_strict_and_pytest():
    for path in ("scripts/strict_diagnostics_triage.json",
                 "scripts/strict_diagnostics.py"):
        assert set(select_gates([path])) == {"strict", "pytest"}


def test_mpi_test_requires_mpi():
    sel = select_gates(["tests/test_mpi_unstructured_partition.py"])
    assert "mpi" in sel


def test_so_rp_python_has_a_gate():
    """The matrix scripts have their own tests, and result_stats.py runs under ctest."""
    assert set(select_gates(["so-rp_swan/matrix/deck.py"])) == {"pytest"}
    assert set(select_gates(["so-rp_swan/comparison/result_stats.py"])) == {"serial", "pytest"}
    assert select_gates(["so-rp_swan/matrix/README.md"]) == {}


@pytest.mark.parametrize("path", [
    "so-rp_swan/par/so-rp_osk_org.swn",
    "so-rp_swan/par/operational/so-rp_osk_org.swn",
    "so-rp_swan/matrix/reference/so-rp_osk_u20_d310_lp300_open.swn",
    "so-rp_swan/matrix/conditions.json",
    "so-rp_swan/matrix/tolerances.json",
    "so-rp_swan/par/uitvoerpunten.par",
])
def test_so_rp_input_asks_pytest(path):
    """The matrix tests check the template and reference deck; a change there
    must not pass as documentation. Real so-rp runs stay outside the gates."""
    assert set(select_gates([path])) == {"pytest"}


def test_so_rp_markdown_needs_no_gate():
    assert select_gates(["so-rp_swan/par/operational/PROVENANCE.md",
                         "so-rp_swan/STANDALONE_RUN.md"]) == {}


def test_bad_base_is_an_error_not_a_clean_tree():
    """A mistyped --base must not read as a clean tree that needs no gate."""
    from select_gates import worktree_changes
    with pytest.raises(SystemExit):
        worktree_changes("no-such-revision-for-select-gates")


def test_the_blame_ignore_list_selects_no_gate():
    assert select_gates([".git-blame-ignore-revs"]) == {}
