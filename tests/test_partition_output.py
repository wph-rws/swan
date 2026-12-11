"""Partitioned wave output (PTHS, PT02HS, PTWFRAC) must keep XPT lower bound 0.

In SWOEXA (src/swanout1.f90), SWPART_ACLOC writes the total wave field to
XPT(:, 0) and the individual spectral partitions to XPT(:, 1:NP). When
XPT is pointed at a thread slice XPT_ARR(:, :, TID_OUT) without bounds
remapping, Fortran resets the lower bound of dimension 2 from 0 to 1.
Then XPT(:, 1) reads the total wave field instead of the first partition,
shifting wind sea and every swell partition by one column.
"""
from __future__ import annotations

import math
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


def _write_bimodal_case(work: Path) -> None:
    """Small 2D stationary grid with swell on the west boundary and cross wind."""
    deck = """\
PROJECT 'PARTOUT' '001'
SET CARTESIAN
MODE STATIONARY TWODIMENSIONAL
COORDINATES CARTESIAN
CGRID REGULAR 0. 0. 0. 10000. 10000. 10 10 CIRCLE 36 0.04 1.0 25
INPGRID BOTTOM REGULAR 0. 0. 0. 1 1 10000. 10000.
READINP BOTTOM 1. 'bottom.bot' 3 0 FREE
WIND 12. 90.
BOUNDSPEC SIDE W CONSTANT PAR 1.5 14.0 0.0 10.
GEN3 KOMEN
BREAKING
FRICTION
NUMERIC ACCUR 0.02 0.02 0.02 98. 20
POINTS 'PTS' 5000. 5000. 7000. 5000. 9000. 5000.
TABLE 'PTS' NOHEAD 'part.tbl' HSIG PTHSIGN PTRTP PTWFRAC
COMPUTE
STOP
"""
    (work / "bottom.bot").write_text("40.0 40.0\n40.0 40.0\n", encoding="utf-8")
    (work / "INPUT").write_text(deck, encoding="utf-8")


def _parse_table(path: Path) -> list[list[float]]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("%"):
            continue
        rows.append([float(tok) for tok in line.split()])
    return rows


def test_partition_output_columns_not_shifted(tmp_path):
    """PTHS (wind sea) and PT02HS (swell) must separate the bimodal field."""
    run1 = tmp_path / "t1"
    run1.mkdir()
    _write_bimodal_case(run1)
    _run_swan(run1, threads=1)

    rows1 = _parse_table(run1 / "part.tbl")
    assert len(rows1) == 3

    for idx, row in enumerate(rows1):
        # Default NOSWLL=5: each PT* quantity writes 6 columns (wind sea + 5 swells).
        assert len(row) == 19, f"point {idx}: unexpected columns {row}"
        hsig = row[0]
        pths, pt02hs = row[1], row[2]
        ptrtp, pt02rtp = row[7], row[8]
        ptwfrac, pt02wfrac = row[13], row[14]
        assert hsig > 1.0, f"point {idx}: unexpected low Hsig={hsig}"
        # With a 14 s swell from the west (0 deg) and a 12 m/s cross wind (90 deg),
        # wind sea and swell must be distinct partitions, each strictly smaller
        # than the total Hsig, and their energy sum must match Hsig^2 closely.
        assert pths > 0.1, f"point {idx}: expected wind-sea partition, got PTHS={pths}"
        assert pt02hs > 0.5, f"point {idx}: expected swell partition, got PT02HS={pt02hs}"
        assert pths < hsig - 0.05, (
            f"point {idx}: PTHS={pths} matches total Hsig={hsig} "
            "(XPT(:,1) is reading the total field column 0)"
        )
        assert pt02hs < hsig - 0.01, (
            f"point {idx}: PT02HS={pt02hs} too close to total Hsig={hsig}"
        )
        # Wind-sea peak period must be much shorter than the 14 s swell peak period.
        assert ptrtp < 8.0, f"point {idx}: expected short wind-sea period, got PTRTP={ptrtp}"
        assert pt02rtp > 10.0, f"point {idx}: expected long swell period, got PT02RTP={pt02rtp}"
        # Wind-sea fraction must be high for wind sea and low for swell.
        assert ptwfrac >= 0.5, f"point {idx}: expected wind-sea fraction >= 0.5, got {ptwfrac}"
        assert pt02wfrac < 0.5, f"point {idx}: expected swell wind fraction < 0.5, got {pt02wfrac}"
        # Energy conservation across the two main partitions.
        hs_recomb = math.hypot(pths, pt02hs)
        assert abs(hs_recomb - hsig) < 0.05, (
            f"point {idx}: hypot(PTHS={pths}, PT02HS={pt02hs})={hs_recomb:.4f} vs Hsig={hsig:.4f}"
        )

    # Multi-thread check: 1T and 4T must produce identical partitioned output.
    run4 = tmp_path / "t4"
    run4.mkdir()
    _write_bimodal_case(run4)
    _run_swan(run4, threads=4)
    assert (run1 / "part.tbl").read_text(encoding="utf-8") == (
        run4 / "part.tbl"
    ).read_text(encoding="utf-8")
