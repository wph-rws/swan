#!/usr/bin/env python3
"""Turn the USGS Delft3D-WAVE model of the Columbia River littoral cell into SWAN decks.

Usage: columbia_river.py RAW OUT

RAW holds the sources of validation/cases/columbia_river.json: the USGS model
input of 2015 (crlc_swan_2015.zip), the NDBC spectra of buoy 46041 of 2015
and the CDIP spectra of the storm window. OUT receives, for every run of the
case, a chain of four SWAN decks (pnw, pnw_250, cr_80, gh_80, from coarse to
fine), the grid, bottom and wind files they read, the output points and the
observed spectra in two columns (frequency in Hz, energy density in m2/Hz).

The USGS model is run through Delft3D-WAVE, which writes the SWAN input
itself from pnw.mdw. This script writes the same input by hand. What it
takes from pnw.mdw is checked against the values below, so that a different
model file stops the script instead of giving a silently different model:

- four nested curvilinear grids, 72 directions over the full circle, 24
  frequencies from 0.03 to 1 Hz;
- third-generation physics with Komen whitecapping, quadruplets, no triads
  (SWAN's default),
  depth-induced breaking with alpha 1 and gamma 0.73, JONSWAP bottom
  friction 0.038, refraction and frequency shift;
- the stopping criterion of SWAN 40.72 (ACCUR 0.02 0.02 0.02 98, at most 15
  iterations) and implicitness 0.5 in direction and frequency;
- per hour a uniform water level, a JONSWAP boundary (peak period, cos^m
  spreading) that varies along each of the three sea sides, and the HRRR
  wind on a 3 km grid;
- the jetties as impermeable obstacles.

Each nested grid takes its boundary from the grid it lies in: the parent
writes 2-D spectra at the edge points of the child (SPECOUT), and the child
reads them with BOUNDNEST1. Delft3D-WAVE nests the same way.
"""

from __future__ import annotations

import datetime as dt
import gzip
import json
import math
import re
import sys
import zipfile
from pathlib import Path

CASE = Path(__file__).resolve().parents[1] / "cases" / "columbia_river.json"
GRIDS = ("pnw", "pnw_250", "cr_80", "gh_80")
PARENT = {"pnw_250": "pnw", "cr_80": "pnw_250", "gh_80": "pnw_250"}
MDW_REFERENCE = dt.datetime(2014, 1, 1)          # ReferenceDate of pnw.mdw
METEO_REFERENCE = dt.datetime(2015, 1, 1)        # "hours since" of the .amu/.amv blocks
EXPECTED = {
    "SimMode": "stationary", "DirConvention": "nautical",
    "GenModePhys": "3", "Breaking": "true", "BreakAlpha": 1.0, "BreakGamma": 0.73,
    "Triads": "false", "WaveSetup": "false", "BedFriction": "jonswap", "BedFricCoef": 0.038,
    "Diffraction": "false", "WindGrowth": "true", "WhiteCapping": "Komen", "Quadruplets": "true",
    "Refraction": "true", "FreqShift": "true",
    "DirSpaceCDD": 0.5, "FreqSpaceCSS": 0.5, "RChHsTm01": 0.02, "RChMeanHs": 0.02,
    "RChMeanTm01": 0.02, "PercWet": 98.0, "MaxIter": "15",
}
DOMAIN = {"DirSpace": "circle", "NDir": "72", "FreqMin": 0.03, "FreqMax": 1.0, "NFreq": "24"}


# ------------------------------------------------------------------ reading


def read_mdw(text: str) -> dict:
    """Sections of a Delft3D-WAVE mdw file as lists of key/value dictionaries."""
    sections: dict[str, list[dict]] = {}
    current = None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("["):
            current = {}
            sections.setdefault(line.strip("[]"), []).append(current)
        elif "=" in line and current is not None:
            key, value = (part.strip() for part in line.split("=", 1))
            current.setdefault(key, []).append(value)
    return sections


def check_mdw(mdw: dict) -> None:
    flat = {}
    for name in ("General", "Processes", "Numerics"):
        for key, values in mdw[name][0].items():
            flat[key] = values[0]
    for key, want in EXPECTED.items():
        have = flat.get(key)
        same = (have is not None and math.isclose(float(have), want, rel_tol=1e-5)) if isinstance(want, float) \
            else have == want
        if not same:
            raise SystemExit(f"pnw.mdw: {key} = {have}, this translation assumes {want}")
    names = [d["Grid"][0] for d in mdw["Domain"]]
    if names != [g + ".grd" for g in GRIDS]:
        raise SystemExit(f"pnw.mdw: domains {names}, expected {GRIDS}")
    for domain in mdw["Domain"]:
        for key, want in DOMAIN.items():
            have = domain[key][0]
            same = math.isclose(float(have), want, rel_tol=1e-5) if isinstance(want, float) else have == want
            if not same:
                raise SystemExit(f"pnw.mdw: {domain['Grid'][0]} {key} = {have}, expected {want}")


def read_grid(text: str) -> tuple[int, int, list[float], list[float]]:
    """A Delft3D RGF grid: M, N and the x and y of the points, row (eta) by row."""
    lines = text.splitlines()
    index = next(i for i, l in enumerate(lines) if re.fullmatch(r"\s*\d+\s+\d+\s*", l))
    m, n = (int(v) for v in lines[index].split())
    numbers, row = [], []
    for line in lines[index + 2:]:
        if "ETA=" in line:
            line = line.split("ETA=")[1].split(None, 1)[1] if len(line.split("ETA=")[1].split()) > 1 else ""
        row += [float(v) for v in line.split()]
    numbers = row
    if len(numbers) != 2 * m * n:
        raise SystemExit(f"grid has {len(numbers)} coordinates, expected {2 * m * n}")
    return m, n, numbers[:m * n], numbers[m * n:]


def read_depth(text: str, m: int, n: int) -> list[float]:
    """Depth at the grid points: the .dep file has one extra row and column."""
    values = [float(v) for v in text.split()]
    if len(values) != (m + 1) * (n + 1):
        raise SystemExit(f"depth file has {len(values)} values, expected {(m + 1) * (n + 1)}")
    return [values[j * (m + 1) + i] for j in range(n) for i in range(m)]


def read_bcw(text: str) -> dict:
    """Boundary tables: per location the parameter names and the rows keyed by time in minutes."""
    tables, current = {}, None
    for line in text.splitlines():
        if line.startswith("table-name"):
            current = {"parameters": [], "rows": {}}
        elif line.startswith("location"):
            tables[line.split("'")[1]] = current
        elif line.startswith("parameter"):
            current["parameters"].append(line.split("'")[1])
        elif line.strip() and line.strip()[0].isdigit() and current is not None:
            values = [float(v) for v in line.split()]
            current["rows"][round(values[0])] = values[1:]
    return tables


def read_meteo(handle, hours: set[int]) -> dict:
    """Blocks of a Delft3D meteo file on an equidistant grid, for the wanted hours only."""
    header, blocks, current, take = {}, {}, None, False
    for raw in handle:
        line = raw.decode() if isinstance(raw, bytes) else raw
        if line.startswith("TIME"):
            hour = float(line.split("=")[1].split()[0])
            if "hours since 2015-01-01 00:00:00" not in line:
                raise SystemExit(f"unexpected time unit in meteo file: {line.strip()}")
            take = hour in hours
            current = [] if take else None
            if take:
                blocks[int(hour)] = current
            continue
        if "=" in line and current is None and not take:
            key, value = (p.strip() for p in line.split("=", 1))
            header.setdefault(key, value)
            continue
        if take:
            current.append(line.split())
    return header, blocks


def wind_at(blocks: dict, hour: int, name: str) -> list[list[str]]:
    """The wind field of an hour; an hour missing from the HRRR file is interpolated
    linearly in time between the nearest hours around it, as Delft3D-WAVE does."""
    if hour in blocks:
        return blocks[hour]
    before = max((h for h in blocks if h < hour), default=None)
    after = min((h for h in blocks if h > hour), default=None)
    if before is None or after is None or after - before > 6:
        raise SystemExit(f"{name}: no wind within 3 hours around hour {hour}")
    w = (hour - before) / (after - before)
    return [[f"{(1 - w) * float(a) + w * float(b):.3f}" for a, b in zip(ra, rb)]
            for ra, rb in zip(blocks[before], blocks[after])]


# ------------------------------------------------------------------ writing


def continued(command: str, items: list[str]) -> str:
    """A command with one item per line: SWAN reads input lines of limited length."""
    return " &\n   ".join([command] + items)


def write_rows(path: Path, fields: list[list[float]], m: int, per_line: int = 10) -> None:
    """One or more fields of a grid, each row of m values starting on a new line (IDLA=3)."""
    with path.open("w") as out:
        for values in fields:
            for start in range(0, len(values), m):
                row = values[start:start + m]
                for k in range(0, m, per_line):
                    out.write(" ".join(f"{v:.3f}" for v in row[k:k + per_line]) + "\n")


def edge_ring(m: int, n: int, x: list[float], y: list[float], step: int = 2) -> list[tuple[float, float]]:
    """Points along the edge of a grid, in order round it, without missing points."""
    order = [(i, 0) for i in range(m)] + [(m - 1, j) for j in range(1, n)] + \
            [(i, n - 1) for i in range(m - 2, -1, -1)] + [(0, j) for j in range(n - 2, 0, -1)]
    ring = []
    for k, (i, j) in enumerate(order):
        if k % step and k != len(order) - 1:
            continue
        px, py = x[j * m + i], y[j * m + i]
        if px == 0.0 and py == 0.0:
            continue
        ring.append((px, py))
    ring.append(ring[0])
    return ring


def deck(grid: str, run: dict, sizes: dict, level: float, boundary: list[str], wind: dict,
         obstacles: list[str], children: list[str]) -> str:
    m, n = sizes[grid]
    lines = [
        f"PROJECT 'CRLC' '{run['id'][-4:]}'",
        f"'Columbia River littoral cell, {run['time']}, grid {grid}'",
        "'Translated from the USGS Delft3D-WAVE model (doi 10.5066/P1R9REKP)'",
        "",
        f"SET LEVEL {level:.3f} NAUTICAL",
        "MODE STATIONARY TWODIMENSIONAL",
        "COORDINATES CARTESIAN",
        f"CGRID CURVILINEAR {m - 1} {n - 1} EXCEPTION 0. 0. CIRCLE 72 0.03 1.0 23",
        f"READGRID COORDINATES 1. '{grid}.xy' 3 0 0 FREE",
        f"INPGRID BOTTOM CURVILINEAR 0 0 {m - 1} {n - 1} EXCEPTION -999.",
        f"READINP BOTTOM 1. '{grid}.bot' 3 0 FREE",
        f"INPGRID WIND REGULAR {wind['x']} {wind['y']} 0. {wind['mx']} {wind['my']} {wind['dx']} {wind['dy']}",
        f"READINP WIND 1. '{wind['file']}' 1 0 FREE",
    ]
    if grid == "pnw":
        lines += ["BOUND SHAPESPEC JONSWAP 3.3 PEAK POWER"] + boundary
    else:
        lines += [f"BOUNDNEST1 NEST 'nest_{grid}.sp2' OPEN"]
    lines += [
        "GEN3 KOMEN",
        "BREAKING CONSTANT 1.0 0.73",
        "FRICTION JONSWAP CONSTANT 0.038",
        "PROP BSBT",
        "NUMERIC ACCUR 0.02 0.02 0.02 98. STATIONARY 15 DIRIMPL 0.5 SIGIMPL CSS=0.5",
    ] + obstacles
    for child in children:
        lines += [f"POINTS 'N{child[:6].upper()}' FILE 'ring_{child}.loc'",
                  f"SPECOUT 'N{child[:6].upper()}' SPEC2D ABS 'nest_{child}.sp2'"]
    lines += ["COMPUTE", "STOP", ""]
    return "\n".join(lines)


# --------------------------------------------------------------- observations


def ndbc_spectra(path: Path) -> dict:
    """NDBC spectral density file: time -> (frequencies, energy)."""
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    frequencies = [float(v) for v in lines[0].split()[5:]]
    spectra = {}
    for line in lines[1:]:
        parts = line.split()
        if not parts or parts[0].startswith("#"):
            continue
        time = dt.datetime(*(int(v) for v in parts[:5]))
        energy = [float(v) for v in parts[5:]]
        if any(e >= 999 for e in energy):
            continue
        spectra[time] = (frequencies, energy)
    return spectra


def cdip_spectra(path: Path) -> dict:
    """CDIP records with good data: buoy -> time (mid-record) -> (frequencies, energy)."""
    data = json.loads(path.read_text())
    out = {}
    for name, buoy in data["buoys"].items():
        out[name] = {}
        for record in buoy["records"]:
            if record["flag"] != 1:
                continue
            # waveTime is the start of the 30-minute record; use its middle
            middle = dt.datetime.fromtimestamp(record["time"], dt.UTC).replace(tzinfo=None) + dt.timedelta(minutes=15)
            out[name][middle] = (buoy["frequency"], record["energy"])
    return out


def nearest_records(spectra: dict, time: dt.datetime, window: dt.timedelta) -> list:
    """The records within the window around a time (both CDIP half hours of the hour, or the NDBC hour)."""
    return [spectra[t] for t in sorted(spectra) if abs(t - time) <= window]


def write_observation(path: Path, records: list) -> None:
    frequencies = records[0][0]
    energy = [sum(r[1][k] for r in records) / len(records) for k in range(len(frequencies))]
    path.write_text("".join(f"{f:.5f} {e:.6g}\n" for f, e in zip(frequencies, energy)))


# --------------------------------------------------------------------- main


def main(raw: Path, out: Path) -> int:
    case = json.loads(CASE.read_text())
    out.mkdir(parents=True, exist_ok=True)
    archive = zipfile.ZipFile(raw / "crlc_swan_2015.zip")
    read = lambda name: archive.read(name).decode()

    mdw = read_mdw(read("pnw.mdw"))
    check_mdw(mdw)
    levels = {round(float(p["Time"][0])): float(p["WaterLevel"][0]) for p in mdw["TimePoint"]}
    bcw = read_bcw(read("pnw.bcw"))

    sizes, rings = {}, {}
    for grid in GRIDS:
        m, n, x, y = read_grid(read(grid + ".grd"))
        sizes[grid] = (m, n)
        write_rows(out / f"{grid}.xy", [x, y], m)
        write_rows(out / f"{grid}.bot", [read_depth(read(grid + ".dep"), m, n)], m)
        if grid in PARENT:
            rings[grid] = edge_ring(m, n, x, y)
            (out / f"ring_{grid}.loc").write_text("".join(f"{px:.2f} {py:.2f}\n" for px, py in rings[grid]))

    # the jetties: sheet obstacles without transmission or reflection
    obstacles, polylines = [], read("pnw_jetties.pol").splitlines()
    k = 0
    while k < len(polylines):
        if polylines[k].strip() and not polylines[k].strip()[0].isdigit() and not polylines[k].strip()[0] == "-":
            count = int(polylines[k + 1].split()[0])
            points = [polylines[k + 2 + p].split()[:2] for p in range(count)]
            obstacles.append(continued("OBSTACLE TRANSM 0. LINE", [f"{float(a):.2f} {float(b):.2f}" for a, b in points]))
            k += 2 + count
        else:
            k += 1
    obt = read("jetties.obt")
    if obt.count("[Obstacle]") != len(obstacles) or "Reflections  = no" not in obt:
        raise SystemExit("jetties.obt does not match the polylines this translation assumes")

    # the buoys: the first four points of pnw.loc, in the order of the case
    loc = read("pnw.loc").split()
    buoys = [(float(loc[2 * k]), float(loc[2 * k + 1])) for k in range(4)]
    (out / case["points_file"]).write_text("".join(f"{px:.2f} {py:.2f}\n" for px, py in buoys))

    times = {run["id"]: dt.datetime.strptime(run["time"], "%Y-%m-%dT%H:%MZ") for run in case["runs"]}
    hours = {round((t - METEO_REFERENCE).total_seconds() / 3600) for t in times.values()}
    near = {h + d for h in hours for d in range(-3, 4)}
    winds = {}
    for name in ("hrrr15_3km.amu", "hrrr15_3km.amv"):
        with archive.open(name) as handle:
            header, blocks = read_meteo(handle, near)
        winds[name] = (header, {h: wind_at(blocks, h, name) for h in hours})
    header = winds["hrrr15_3km.amu"][0]
    mx, my = int(header["n_cols"]) - 1, int(header["n_rows"]) - 1
    grid_wind = {"x": header["x_llcenter"], "y": header["y_llcenter"], "mx": mx, "my": my,
                 "dx": header["dx"], "dy": header["dy"]}

    ndbc = ndbc_spectra(raw / "46041w2015.txt.gz")
    cdip = cdip_spectra(raw / "columbia_river_cdip_2015-12.json")
    sources = {"ndbc46041": ndbc, **cdip}

    for run in case["runs"]:
        time = times[run["id"]]
        minutes = round((time - MDW_REFERENCE).total_seconds() / 60)
        hour = round((time - METEO_REFERENCE).total_seconds() / 3600)
        level = levels[minutes]
        # boundary: per side the parameters at the distances along it
        boundary = []
        for side in mdw["Boundary"]:
            name = side["Name"][0]
            table = bcw[name]
            row = table["rows"][minutes]
            distances = [float(d) for d in side["CondSpecAtDist"]]
            count = len(distances)
            if len(row) != 4 * count:
                raise SystemExit(f"boundary {name}: {len(row)} values for {count} points")
            parts = [f"{distances[p]:.1f} {row[p]:.3f} {row[count + p]:.3f} {row[2 * count + p]:.2f} {row[3 * count + p]:.1f}"
                     for p in range(count)]
            boundary.append(continued("BOUNDSPEC SEGMENT XY " + " ".join(
                f"{float(side[k][0]):.2f}" for k in ("StartCoordX", "StartCoordY", "EndCoordX", "EndCoordY"))
                + " VARIABLE PAR", parts))
        wind_file = f"wind_{run['id']}.dat"
        with (out / wind_file).open("w") as handle:
            for name in ("hrrr15_3km.amu", "hrrr15_3km.amv"):
                rows = winds[name][1][hour]
                if len(rows) != my + 1:
                    raise SystemExit(f"{name} hour {hour}: {len(rows)} rows, expected {my + 1}")
                handle.writelines(" ".join(r) + "\n" for r in rows)
        wind = dict(grid_wind, file=wind_file)
        chain = run["deck"]
        for grid in GRIDS:
            children = [c for c, p in PARENT.items() if p == grid]
            text = deck(grid, run, sizes, level, boundary, wind, obstacles, children)
            name = next(d for d in chain if d.endswith(f"_{grid}.swn"))
            (out / name).write_text(text)
        for station, files in run.get("observations", {}).items():
            window = dt.timedelta(minutes=30)
            records = nearest_records(sources[station], time, window)
            if not records:
                raise SystemExit(f"no observation of {station} near {time}; remove it from the case")
            write_observation(out / files[0], records)
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
