#!/usr/bin/env python3
"""Analytical test of waves on a current that varies along the wave direction.

A channel of 5000 x 10000 m with a flat bottom of 10 m. Waves enter on the
west side (JONSWAP, Hs 1 m, Tp 6 s, cos^40 directional distribution, mean
direction normal to the boundary). A current along x is zero up to
x = 1000 m, grows linearly to its final speed at x = 4000 m and stays
there. Source terms are off. The cases are an opposing and a following
current of 0.5 m/s, each with the implicit scheme in frequency space
(`SIGIMPL`, the default, solved by SWSIP) and with the explicit scheme
(`SIGEXPL`, solved by SOLMT1), and a run without current.

With a current, SWAN must shift the action density in relative frequency at
every grid point. That is the only path in which SWSIP and SOLMT1 are used
for a stationary run; a deck without a current or a changing depth never
reaches them.

The reference is linear theory, computed in this runner, not stored SWAN
output. Along a current that varies only in x, the absolute frequency
w = sigma + k_x U and the wave number along y are conserved for each wave
component, and so is the x-flux of wave action, (cg_x + U) N (Bretherton
and Garrett 1968). Energy is sigma N. The runner integrates this over the
boundary spectrum in absolute frequency and direction; components that
would be blocked, or whose relative frequency would exceed the highest
frequency of the computational grid (1 Hz), are dropped, as SWAN drops
them. The run without current must keep Hs constant along the channel;
that shows that the channel is wide enough for the shadow of its corners
to miss the output points.

The runner compares moments of SWAN's own one-dimensional spectrum in
relative frequency (SPECOUT ... SPEC1D RELATIVE), summed over the bins of the
computational grid: Hs from m0 and the mean relative period 2 pi m0/m1. It
does not use HSIGN and RTM01 from a table, because SWAN adds a parametric
tail above the highest frequency to those; on the opposing current, where
the spectrum rises at 1 Hz, that tail lowers RTM01 by 4.5% against a theory
that stops at 1 Hz, whatever the resolution.

Gates (fixed before the final runs, from a prototype on the same grid with
60, 120 and 240 frequencies; at 60 the largest deviation was 0.9% in the
mean period and 0.4% in Hs, and both halved with each refinement, as
first-order upwinding in frequency should): Hs and the mean relative period
within 2% of theory, Hs without
current constant to 0.5%, depth as read within 0.02 m, convergence at
least 99.5%. If the frequency shift were missing, Hs at the end of the
opposing current would be about 5% off; `--self-check` runs that case with
`OFF FSHIFT` and requires that the gate rejects it.

`--threads 1 2 4` runs the opposing SIGIMPL case once per thread count
(OMP_NUM_THREADS) with Hs and RTM01 on the whole grid, and requires the
same output files, byte for byte.

The reference values and the measurements behind the gates are in the commit
that added this runner.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

GRAVITY = 9.81
DEPTH = 10.0
NX, NY = 100, 50
DX, DY = 50.0, 200.0
XLEN, YLEN = NX * DX, NY * DY
POINTS_X = (500.0, 2000.0, 3000.0, 4500.0)
POINT_Y = 5000.0
RAMP_START, RAMP_END = 1000.0, 4000.0
SPEED = 0.5
PEAK_PERIOD = 6.0
POWER = 40.0
LOWEST_FREQUENCY, HIGHEST_FREQUENCY, FREQUENCIES = 0.04, 1.0, 60
DIRECTIONS = 36

DEPTH_TOLERANCE = 0.02
HSIG_TOLERANCE = 0.02
PERIOD_TOLERANCE = 0.02
NO_CURRENT_TOLERANCE = 0.005
CONVERGENCE_MINIMUM = 99.5

SCHEMES = {"sigimpl": "", "sigexpl": "NUMERIC STOPC SIGEXPL"}


# ----------------------------------------------------------------------------
# Linear theory
# ----------------------------------------------------------------------------

def wave_number(sigma: float, depth: float = DEPTH) -> float:
    """k from sigma^2 = g k tanh(kd), by Newton from the larger limit."""
    k = max(sigma * sigma / GRAVITY, sigma / math.sqrt(GRAVITY * depth))
    for _ in range(60):
        t = math.tanh(k * depth)
        step = (GRAVITY * k * t - sigma * sigma) / (
            GRAVITY * t + GRAVITY * k * depth * (1.0 - t * t))
        k -= step
        if abs(step) < 1.0e-13 * k:
            break
    return k


def relative_frequency(k: float, depth: float = DEPTH) -> float:
    return math.sqrt(GRAVITY * k * math.tanh(k * depth))


def group_velocity(k: float, depth: float = DEPTH) -> float:
    kd = k * depth
    n = 0.5 * (1.0 + (2.0 * kd / math.sinh(2.0 * kd) if kd < 20.0 else 0.0))
    return n * relative_frequency(k, depth) / k


def jonswap_shape(frequency: float, peak: float, gamma: float = 3.3) -> float:
    width = 0.07 if frequency <= peak else 0.09
    return ((peak / frequency) ** 5 * math.exp(-1.25 * (peak / frequency) ** 4)
            * gamma ** math.exp(-0.5 * ((frequency - peak) / (width * peak)) ** 2))


def current(x: float, speed: float) -> float:
    """Current along x (positive = with the waves)."""
    if x <= RAMP_START:
        return 0.0
    if x >= RAMP_END:
        return speed
    return speed * (x - RAMP_START) / (RAMP_END - RAMP_START)


def theory(u: float) -> tuple[float, float]:
    """(m0, m1) of the local spectrum in relative frequency on current u.

    m0 = sum of energy, m1 = sum of sigma * energy, both for a boundary
    spectrum whose m0 is normalised by the caller through a ratio.
    """
    peak = 1.0 / PEAK_PERIOD
    edges = [0.03 * (1.5 / 0.03) ** (i / 400) for i in range(401)]
    angles = [math.radians(-60.0 + 120.0 * j / 120) for j in range(121)]
    step = angles[1] - angles[0]
    sigma_max = 2.0 * math.pi * HIGHEST_FREQUENCY
    m0 = m1 = 0.0
    for low, high in zip(edges, edges[1:]):
        frequency = 0.5 * (low + high)
        omega = 2.0 * math.pi * frequency
        energy = jonswap_shape(frequency, peak) * (high - low)
        k0 = wave_number(omega)
        cg0 = group_velocity(k0)
        for angle in angles:
            share = energy * math.cos(angle) ** POWER * step
            if share < 1.0e-14 * energy:
                continue
            ky = k0 * math.sin(angle)
            kx = k0 * math.cos(angle)
            solved = False
            for _ in range(100):
                k = math.hypot(kx, ky)
                slope = group_velocity(k) * kx / k + u     # d(w)/d(kx)
                if slope <= 0.0:
                    break                                   # blocked
                change = (relative_frequency(k) + kx * u - omega) / slope
                kx -= change
                if kx <= 0.0:
                    break
                if abs(change) < 1.0e-12 * k0:
                    solved = True
                    break
            if not solved:
                continue
            k = math.hypot(kx, ky)
            sigma = relative_frequency(k)
            if sigma > sigma_max:
                continue
            flux = group_velocity(k) * kx / k + u
            local = share * (sigma / omega) * cg0 * math.cos(angle) / flux
            m0 += local
            m1 += sigma * local
    return m0, m1


def expected_ratios(speed: float) -> list[tuple[float, float]]:
    """(Hs ratio, RTM01 ratio) at each output point against the first."""
    reference = theory(current(POINTS_X[0], speed))
    result = []
    for x in POINTS_X:
        m0, m1 = theory(current(x, speed))
        hs = math.sqrt(m0 / reference[0])
        period = (m0 / m1) / (reference[0] / reference[1])
        result.append((hs, period))
    return result


# ----------------------------------------------------------------------------
# Decks
# ----------------------------------------------------------------------------

def write_case(directory: Path, speed: float, numeric: str,
               extra: str = "", grid_output: bool = False) -> None:
    directory.mkdir(parents=True)
    row = " ".join(f"{DEPTH:.2f}" for _ in range(NX + 1))
    (directory / "bottom.bot").write_text("\n".join(row for _ in range(NY + 1)) + "\n")
    ux = " ".join(f"{current(i * DX, speed):.6f}" for i in range(NX + 1))
    uy = " ".join("0.0" for _ in range(NX + 1))
    (directory / "current.cur").write_text(
        "\n".join(ux for _ in range(NY + 1)) + "\n"
        + "\n".join(uy for _ in range(NY + 1)) + "\n")
    points = " ".join(f"{x:.1f} {POINT_Y:.1f}" for x in POINTS_X)
    block = ("BLOCK 'COMPGRID' NOHEADER 'grid.blk' LAYOUT 3 HSIGN RTM01\n"
             if grid_output else "")
    (directory / "INPUT").write_text(
        "PROJECT 'CURG' '001'\n"
        "SET NAUTICAL\n"
        "MODE STATIONARY TWODIMENSIONAL\n"
        "COORDINATES CARTESIAN\n"
        f"CGRID REGULAR 0. 0. 0. {XLEN:.1f} {YLEN:.1f} {NX} {NY} "
        f"CIRCLE {DIRECTIONS} {LOWEST_FREQUENCY} {HIGHEST_FREQUENCY} {FREQUENCIES}\n"
        f"INPGRID BOTTOM REGULAR 0. 0. 0. {NX} {NY} {DX:.1f} {DY:.1f}\n"
        "READINP BOTTOM 1.0 'bottom.bot' 3 0 FREE\n"
        f"INPGRID CURRENT REGULAR 0. 0. 0. {NX} {NY} {DX:.1f} {DY:.1f}\n"
        "READINP CURRENT 1.0 'current.cur' 3 0 0 FREE\n"
        "BOUND SHAPESPEC JONSWAP 3.3 PEAK DSPR POWER\n"
        f"BOUNDSPEC SIDE WEST CONSTANT PAR 1.0 {PEAK_PERIOD} 270.0 {POWER}\n"
        "OFF SOURCES\n"
        f"{extra}"
        f"{numeric}\n"
        "OUTPUT OPTIONS '%' TABLE 16 BLOCK 9 6\n"
        f"POINTS 'TRANSECT' {points}\n"
        "TABLE 'TRANSECT' NOHEADER 'transect.tbl' XP YP DEPTH VEL\n"
        "SPECOUT 'TRANSECT' SPEC1D RELATIVE 'transect.sp1'\n"
        f"{block}"
        "COMPUTE\n"
        "STOP\n")


def read_table(path: Path) -> list[tuple[float, float, float]]:
    """(x, depth, u) per output point."""
    rows = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.strip() or line.lstrip().startswith("%"):
            continue
        fields = [float(token) for token in line.split()]
        rows.append((fields[0], fields[2], fields[3]))
    if len(rows) != len(POINTS_X):
        raise RuntimeError(f"{path}: {len(rows)} rows, {len(POINTS_X)} expected")
    return rows


def read_moments(path: Path) -> list[tuple[float, float]]:
    """(m0, m1) per location from a SWAN 1D spectral file, without a tail.

    Each bin counts with the width between the geometric midpoints to its
    neighbours (half a bin at either end). Exception values count as zero.
    """
    lines = path.read_text(errors="replace").splitlines()
    frequencies: list[float] = []
    spectra: list[list[float]] = []
    index = 0
    while index < len(lines):
        keyword = lines[index].split()[0] if lines[index].split() else ""
        if keyword == "RFREQ":
            count = int(lines[index + 1].split()[0])
            frequencies = [float(lines[index + 2 + j].split()[0]) for j in range(count)]
            index += 2 + count
        elif keyword == "LOCATION":
            spectra.append([max(float(lines[index + 1 + j].split()[0]), 0.0)
                            for j in range(len(frequencies))])
            index += 1 + len(frequencies)
        else:
            index += 1
    if not frequencies or len(spectra) != len(POINTS_X):
        raise RuntimeError(f"{path}: {len(spectra)} spectra, {len(POINTS_X)} expected")
    edges = ([frequencies[0]]
             + [math.sqrt(a * b) for a, b in zip(frequencies, frequencies[1:])]
             + [frequencies[-1]])
    result = []
    for spectrum in spectra:
        m0 = m1 = 0.0
        for j, density in enumerate(spectrum):
            width = edges[j + 1] - edges[j]
            m0 += density * width
            m1 += frequencies[j] * density * width
        result.append((m0, m1))
    return result


def final_accuracy(print_path: Path) -> float:
    values = [float(line.split("accuracy OK in")[1].split("%")[0])
              for line in print_path.read_text(errors="replace").splitlines()
              if "accuracy OK in" in line]
    if not values:
        raise RuntimeError(f"{print_path}: no convergence history")
    return values[-1]


# ----------------------------------------------------------------------------
# Checks
# ----------------------------------------------------------------------------

def check_case(directory: Path, speed: float,
               expected: list[tuple[float, float]] | None) -> str:
    """Raise RuntimeError when a gate fails; return a one-line summary.

    `expected` holds the theoretical (Hs, period) ratios against the first
    point; None means the run without current.
    """
    rows = read_table(directory / "transect.tbl")
    for x, (_, depth, u) in zip(POINTS_X, rows):
        if abs(depth - DEPTH) > DEPTH_TOLERANCE:
            raise RuntimeError(f"DEPTH {depth} at x={x}, {DEPTH} expected")
        if abs(u - current(x, speed)) > 1.0e-3:
            raise RuntimeError(
                f"current {u} at x={x}, {current(x, speed)} expected "
                "(orientation of the current file?)")
    accuracy = final_accuracy(directory / "PRINT")
    if accuracy < CONVERGENCE_MINIMUM:
        raise RuntimeError(f"convergence {accuracy} < {CONVERGENCE_MINIMUM}")
    moments = read_moments(directory / "transect.sp1")
    hsig = [4.0 * math.sqrt(m0) for m0, _ in moments]
    period = [m0 / m1 for m0, m1 in moments]
    hs0, period0 = hsig[0], period[0]
    if expected is None:
        worst = max(abs(value / hs0 - 1.0) for value in hsig)
        if worst > NO_CURRENT_TOLERANCE:
            raise RuntimeError(f"Hs not constant without current (deviation {worst:.4f})")
        return f"Hs constant to {worst:.4f}"
    worst_hs = worst_period = 0.0
    for x, hs, tm, (hs_ratio, period_ratio) in zip(POINTS_X, hsig, period, expected):
        hs_dev = (hs / hs0) / hs_ratio - 1.0
        period_dev = (tm / period0) / period_ratio - 1.0
        if abs(hs_dev) > HSIG_TOLERANCE:
            raise RuntimeError(
                f"Hs ratio {hs / hs0:.4f} at x={x}, theory {hs_ratio:.4f} "
                f"(deviation {hs_dev:+.4f})")
        if abs(period_dev) > PERIOD_TOLERANCE:
            raise RuntimeError(
                f"mean relative period ratio {tm / period0:.4f} at x={x}, theory "
                f"{period_ratio:.4f} (deviation {period_dev:+.4f})")
        worst_hs = max(worst_hs, abs(hs_dev))
        worst_period = max(worst_period, abs(period_dev))
    return (f"at x={POINTS_X[-1]:.0f} Hs ratio {hsig[-1] / hs0:.4f} (theory "
            f"{expected[-1][0]:.4f}), period ratio {period[-1] / period0:.4f} "
            f"(theory {expected[-1][1]:.4f}); largest deviation Hs "
            f"{worst_hs:.4f}, period {worst_period:.4f}")


def run_swan(executable: Path, directory: Path, threads: int | None = None) -> float:
    environment = dict(os.environ)
    if threads is not None:
        environment["OMP_NUM_THREADS"] = str(threads)
    started = time.monotonic()
    result = subprocess.run([str(executable)], cwd=directory, env=environment,
                            stdout=subprocess.DEVNULL, check=False)
    if result.returncode or not (directory / "norm_end").is_file():
        raise RuntimeError(f"{directory.name} failed (exit {result.returncode}); see PRINT")
    return time.monotonic() - started


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--swan-executable", required=True)
    parser.add_argument("--work-directory", required=True)
    parser.add_argument("--self-check", action="store_true",
                        help="also require that the gate rejects OFF FSHIFT")
    parser.add_argument("--threads", type=int, nargs="+",
                        help="compare the grid output at these OMP_NUM_THREADS")
    arguments = parser.parse_args()
    try:
        executable = Path(arguments.swan_executable).expanduser().resolve()
        if not executable.is_file():
            raise FileNotFoundError(f"SWAN executable not found: {executable}")
        work = Path(arguments.work_directory).expanduser().resolve()
        if work.exists():
            shutil.rmtree(work)
        work.mkdir(parents=True)

        if arguments.threads:
            # A thread count may be repeated: a race can show in a few runs only.
            first = None
            for run, threads in enumerate(arguments.threads, start=1):
                case = work / f"run{run}_threads_{threads}"
                write_case(case, -SPEED, "", grid_output=True)
                run_swan(executable, case, threads)
                output = ((case / "grid.blk").read_bytes(),
                          (case / "transect.sp1").read_bytes())
                if first is None:
                    first = output
                elif output != first:
                    raise RuntimeError(
                        f"run {run} with {threads} threads differs from run 1 "
                        f"with {arguments.threads[0]} threads")
            print(f"same output in {len(arguments.threads)} runs at "
                  f"{sorted(set(arguments.threads))} threads")
            return 0

        case = work / "no_current"
        write_case(case, 0.0, "")
        elapsed = run_swan(executable, case)
        print(f"no_current: {check_case(case, 0.0, None)} ({elapsed:.1f} s)")
        for speed, label in ((-SPEED, "opposing"), (SPEED, "following")):
            expected = expected_ratios(speed)
            for scheme, numeric in SCHEMES.items():
                case = work / f"{label}_{scheme}"
                write_case(case, speed, numeric)
                elapsed = run_swan(executable, case)
                print(f"{case.name}: {check_case(case, speed, expected)} ({elapsed:.1f} s)")
        if arguments.self_check:
            case = work / "opposing_no_shift"
            write_case(case, -SPEED, "", extra="OFF FSHIFT\n")
            run_swan(executable, case)
            try:
                summary = check_case(case, -SPEED, expected_ratios(-SPEED))
            except RuntimeError as rejected:
                print(f"{case.name}: rejected as it should be ({rejected})")
            else:
                raise RuntimeError(
                    f"{case.name}: the gate accepts a run without frequency shift ({summary})")
    except (FileNotFoundError, OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
