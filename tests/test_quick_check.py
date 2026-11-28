"""The comparison rules of scripts/quick_check.py, on small synthetic files."""

import importlib.util
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "quick_check.py"
spec = importlib.util.spec_from_file_location("quick_check", SCRIPT)
quick_check = importlib.util.module_from_spec(spec)
sys.modules["quick_check"] = quick_check
spec.loader.exec_module(quick_check)

TOL = dict(quick_check.DEFAULT_TOLERANCES)

TABLE = """%
%
% Run:001   Table:COMPGRID          SWAN version:41.51AB
%
%       Xp            Yp            Hsig          Tm01          Dir           RTpeak        Qb
%       [m]           [m]           [m]           [sec]         [degr]        [sec]         [ ]
%
           0.            0.       {h0}        4.9949       {d0}       5.9222      {q0}
         100.            0.       -9.00000      -9.0000      -999.000      -9.0000      -9.000000
"""


def table(h0="1.00078", d0="359.950", q0="0.100000"):
    return TABLE.format(h0=h0, d0=d0, q0=q0)


def by_quantity(differences):
    return {d.quantity: d for d in differences}


def test_identical_tables_have_no_difference():
    result = by_quantity(quick_check.compare_file("t.tbl", table(), table(), {}, TOL))
    assert all(d.max == 0 and d.within() for d in result.values())
    assert "Xp" not in result


def test_height_is_judged_in_metres_and_dry_points_are_left_out():
    result = by_quantity(quick_check.compare_file(
        "t.tbl", table(h0="1.00178"), table(), {}, TOL))
    assert abs(result["Hsig"].max - 0.001) < 1e-9 and result["Hsig"].within()
    assert result["Hsig"].points == 1
    result = by_quantity(quick_check.compare_file(
        "t.tbl", table(h0="1.00300"), table(), {}, TOL))
    assert not result["Hsig"].within()


def test_direction_is_compared_as_an_angle():
    result = by_quantity(quick_check.compare_file(
        "t.tbl", table(d0="0.020"), table(d0="359.950"), {}, TOL))
    assert abs(result["Dir"].max - 0.07) < 1e-6 and result["Dir"].within()


def test_a_point_dry_in_one_run_only_is_beyond_tolerance():
    result = by_quantity(quick_check.compare_file(
        "t.tbl", table(h0="-9.00000"), table(), {}, TOL))
    assert not result["Hsig"].within()


def test_other_quantities_are_relative_to_their_largest_value():
    result = by_quantity(quick_check.compare_file(
        "t.tbl", table(q0="0.100050"), table(), {}, TOL))
    assert result["Qb"].within()
    result = by_quantity(quick_check.compare_file(
        "t.tbl", table(q0="0.100200"), table(), {}, TOL))
    assert not result["Qb"].within()


def test_a_block_file_takes_its_quantity_from_the_deck():
    deck = ("BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN\n"
            "BLOCK 'COMPGRID' NOHEADER 'three.blk' LAYOUT 3 HSIGN DIR &\n"
            "      TM01\n"
            "BLOCK 'COMPGRID' NOHEADER 'timed.blk' LAYOUT 3 HSIGN &\n"
            "      OUTPUT 20260101.000000 10 MIN\n")
    blocks = quick_check.block_quantities(deck)
    assert blocks["hs.blk"] == (["HSIGN"], False)
    assert blocks["three.blk"] == (["HSIGN", "DIR", "TM01"], False)
    assert blocks["timed.blk"] == (["HSIGN"], True)
    result = quick_check.compare_file("three.blk", "1.0 2.0 10.0 20.0 5.0 6.0",
                                      "1.0005 2.0 10.0 20.0 5.0 6.02", blocks, TOL)
    assert [d.quantity for d in result] == ["HSIGN", "DIR", "TM01"]
    assert result[0].within() and result[1].within() and not result[2].within()


def test_spectra_are_compared_after_their_factor():
    a = "SWAN   1\nFACTOR\n  0.1E-03\n  100  200\n  300  400\n"
    b = "SWAN   1\nFACTOR\n  0.2E-03\n   50  100\n  150  200\n"
    result = quick_check.compare_file("s.spc", a, b, {}, TOL)
    assert all(d.max < 1e-12 for d in result)


def test_the_quick_table_takes_the_output_times_of_the_deck():
    deck = ("CGRID REGULAR 0 0 0 1 1 1 1 CIRCLE 36 0.04 1 24\n"
            "BLOCK 'COMPGRID' NOHEADER 'hs.blk' LAYOUT 3 HSIGN &\n"
            "      OUTPUT 20260101.000000 10 MIN\n"
            "COMPUTE NONSTATIONARY 20260101.000000 1 MIN 20260101.010000\n"
            "STOP\n")
    text = quick_check.with_quick_table(deck)
    line = [l for l in text.splitlines() if quick_check.QC_TABLE in l][0]
    assert "TIME XP" in line and line.endswith("OUTPUT 20260101.000000 10 MIN")
    assert text.index(quick_check.QC_TABLE) < text.index("COMPUTE NONSTATIONARY")


def test_binned_quantities_only_count_the_points_that_moved():
    result = quick_check.compare_values("RTpeak", "binned", [5.92, 6.51], [5.92, 5.92], TOL)
    assert result.within() and result.note == "1 of 2 points on another bin"


def test_iterations_count_the_first_sweeps():
    text = " iteration    1; sweep 1\n iteration    1; sweep 2\n iteration    2; sweep 1\n"
    assert quick_check.iterations(text) == 2


def test_a_difference_beyond_tolerance_is_noise_only_when_the_noise_build_moves_as_far():
    base = table()
    candidate = by_quantity(quick_check.compare_file("t.tbl", table(h0="1.00578"), base, {}, TOL))
    larger = by_quantity(quick_check.compare_file("t.tbl", table(h0="1.00878"), base, {}, TOL))
    smaller = by_quantity(quick_check.compare_file("t.tbl", table(h0="1.00278"), base, {}, TOL))
    assert not candidate["Hsig"].within()
    assert quick_check.within_noise(candidate["Hsig"], larger["Hsig"])
    assert not quick_check.within_noise(candidate["Hsig"], smaller["Hsig"])
    assert not quick_check.within_noise(candidate["Hsig"], None)


def test_a_point_dry_in_one_run_only_is_noise_only_if_the_noise_build_has_one_too():
    base = table()
    dry = by_quantity(quick_check.compare_file("t.tbl", table(h0="-9.00000"), base, {}, TOL))
    wet = by_quantity(quick_check.compare_file("t.tbl", table(h0="1.00878"), base, {}, TOL))
    assert not quick_check.within_noise(dry["Hsig"], wet["Hsig"])
    assert quick_check.within_noise(dry["Hsig"], dry["Hsig"])


def test_iterations_are_noise_when_the_noise_build_moves_them_as_far():
    assert quick_check.iterations_within_noise(34, 30, 34)
    assert not quick_check.iterations_within_noise(34, 30, 33)
    assert quick_check.iterations_within_noise(28, 30, 33)
    assert not quick_check.iterations_within_noise(34, 30, 31)


def test_the_noise_is_judged_by_the_rms_and_not_by_the_largest_difference():
    base = [1.0] * 10
    candidate = quick_check.compare_values("Hsig", "height", [1.004] + [1.0] * 9, base, TOL)
    noise = quick_check.compare_values("Hsig", "height", [1.002] * 4 + [1.0] * 6, base, TOL)
    assert candidate.max > noise.max and candidate.rms <= 1.5 * noise.rms
    assert quick_check.within_noise(candidate, noise)
    spread = quick_check.compare_values("Hsig", "height", [1.004] * 10, base, TOL)
    assert not quick_check.within_noise(spread, noise)
