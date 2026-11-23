#!/usr/bin/env python3
"""Turn GLOBEX condition A1 into a one-dimensional SWAN case.

Usage: globex.py RAW OUT

RAW holds A1.zip of the GLOBEX data base (Zenodo record 4009405): the
surface elevation at 181 wave-gauge positions along the Scheldt flume of
Deltares (WG_A1.txt, 128 Hz, 69 minutes, combined from ten sessions of the
same paddle signal) and the gauge positions (xWG_A1.txt). OUT receives the
deck of each run of validation/cases/globex_a1.json, the bottom profile, the
boundary spectrum and, per scored gauge, the observed variance density
spectrum in two columns (frequency in Hz, density in m2/Hz).

The flume (Ruessink et al. 2013, Michallet et al. 2014): wave maker at
x = 0, a horizontal bed 0.85 m below still water up to the toe of a 1:80
concrete slope at x = 16.57 m, still-water shoreline at x = 84.57 m. The bed
was scanned, but only a figure of the scan is published, so the nominal
profile is used. Condition A1 is a JONSWAP spectrum with Hs = 0.10 m,
Tp = 1.58 s and gamma = 3.3, made with second-order wave generation.

The boundary of the model is the gauge at x = 6.96 m, the only one that
stayed in place during the ten sessions. Its spectrum, including what the
beach reflects, is the boundary spectrum; long-crested waves are given a
directional spreading of 5 degrees. There is no wind, so quadruplets are
switched off, as SWAN asks.

Spectra: Welch's method with Hann windows of 4096 samples (32 s, so
0.031 Hz resolution) and half overlap, on the longest stretch of a gauge
record without missing values. Gauges with less than ten minutes of data,
and gauges in less than 4 cm of still water, are not used.
"""

from __future__ import annotations

import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import welch

CASE = Path(__file__).resolve().parents[1] / "cases" / "globex_a1.json"
FS = 128.0
TOE, DEPTH, SLOPE = 16.57, 0.85, 1.0 / 80.0
X0, X1, DX = 6.96, 86.96, 0.1          # model from the boundary gauge to beyond the shoreline


def depth(x: np.ndarray) -> np.ndarray:
    return np.where(x < TOE, DEPTH, DEPTH - (x - TOE) * SLOPE)


def longest_valid(series: np.ndarray) -> np.ndarray:
    valid = np.isfinite(series)
    best, start, best_range = 0, None, (0, 0)
    for k, ok in enumerate(np.append(valid, False)):
        if ok and start is None:
            start = k
        elif not ok and start is not None:
            if k - start > best:
                best, best_range = k - start, (start, k)
            start = None
    return series[best_range[0]:best_range[1]]


def spectrum(series: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    f, e = welch(series, fs=FS, window="hann", nperseg=4096, noverlap=2048, detrend="constant")
    return f, e


def deck(run: dict) -> str:
    mxc = round((X1 - X0) / DX)
    triad = run["triad"]
    return "\n".join([
        "PROJECT 'GLOBEX' 'A1'",
        f"'GLOBEX condition A1, run {run['id']}: Scheldt flume, 1:80 slope'",
        "'Hs 0.10 m, Tp 1.58 s, JONSWAP gamma 3.3; boundary at x = 6.96 m'",
        "",
        "SET DEPMIN 0.005",
        "MODE STATIONARY ONEDIMENSIONAL",
        "COORDINATES CARTESIAN",
        f"CGRID REGULAR {X0} 0. 0. {X1 - X0:.2f} 0. {mxc} 0 SECTOR -45. 45. 90 0.15 3.0 32",
        f"INPGRID BOTTOM REGULAR {X0} 0. 0. {mxc} 0 {DX} 1.",
        "READINP BOTTOM 1. 'flume.bot' 1 0 FREE",
        "BOUNDSPEC SIDE WEST CONSTANT FILE 'boundary.sp1' 1",
        "GEN3",
        "OFF QUADRUPL",
        "BREAKING",
        triad,
        "SETUP",
        "COMPUTE",
        "STOP",
        "",
    ])


def write_boundary(path: Path, f: np.ndarray, e: np.ndarray) -> None:
    keep = (f >= 0.1) & (f <= 3.2)
    lines = ["SWAN   1", "$ GLOBEX A1, gauge at x = 6.96 m, Welch spectrum", "LOCATIONS", "     1",
             f"   {X0:.2f}   0.00", "AFREQ", f"   {int(keep.sum())}"]
    lines += [f"   {v:.5f}" for v in f[keep]]
    lines += ["QUANT", "     3", "VaDens", "m2/Hz", "   -0.9900E+02", "CDIR", "degr", "   -0.9990E+03",
              "DSPRDEGR", "degr", "   -0.9000E+01", "LOCATION     1"]
    lines += [f"   {v:.6e}   0.0   5.0" for v in e[keep]]
    path.write_text("\n".join(lines) + "\n")


def main(raw: Path, out: Path) -> int:
    case = json.loads(CASE.read_text())
    out.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(next(raw.glob("*A1.zip"))) as archive:
        x = np.array([float(v) for v in archive.read("xWG_A1.txt").split()])
        with archive.open("WG_A1.txt") as handle:
            data = pd.read_csv(handle, sep=r"\s+", header=None, dtype=np.float32).to_numpy()
    if data.shape[1] != x.size:
        raise SystemExit(f"{data.shape[1]} gauge columns, {x.size} positions")

    grid = X0 + DX * np.arange(round((X1 - X0) / DX) + 1)
    (out / "flume.bot").write_text("".join(f"{d:.4f}\n" for d in depth(grid)))

    positions = {s["id"]: s for s in case["stations"]}
    points = []
    for station in sorted(case["stations"], key=lambda s: s["point"]):
        k = int(station["id"].split("_")[1])           # gauge number, 1-based, in WG_A1.txt
        if abs(x[k - 1] - station["x"]) > 1e-3:
            raise SystemExit(f"{station['id']}: position {x[k - 1]} in the data, {station['x']} in the case")
        points.append(f"{x[k - 1]:.3f} 0.0")
    (out / case["points_file"]).write_text("\n".join(points) + "\n")

    for station in positions.values():
        k = int(station["id"].split("_")[1])
        series = longest_valid(data[:, k - 1].astype(float))
        if series.size < 10 * 60 * FS:
            raise SystemExit(f"{station['id']}: only {series.size / FS:.0f} s of data; remove it from the case")
        f, e = spectrum(series)
        (out / f"obs_{station['id']}.dat").write_text("".join(f"{a:.5f} {b:.6e}\n" for a, b in zip(f, e)))
        if k == 1:
            write_boundary(out / "boundary.sp1", f, e)
    for run in case["runs"]:
        (out / run["deck"]).write_text(deck(run))
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
