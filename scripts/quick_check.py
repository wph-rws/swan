#!/usr/bin/env python3
"""The quick check of a change while working: build, test, compare, in minutes.

This is the one check to run after each step of work on the code. The full
gates (scripts/select_gates.py) run once per change set, before a merge.

It does four things:

1. builds the working tree incrementally (an OpenMP build, configured with
   gfortran-16 if the directory does not exist yet);
2. runs CTest in that build, without its two slowest tests;
3. runs a set of small decks that together cover the main routes of SWAN
   (stationary and nonstationary, regular, spherical and unstructured grids,
   a current, the so-rp physics, ST6, and Voordelta as a larger grid) at
   several thread counts, and requires the output to be the same at every
   thread count, byte for byte;
4. runs the same decks with a build of a base commit and tells, for every
   output file, both whether it is byte-identical (SHA-256) and, if not, how
   large the difference is per quantity, against a tolerance in the unit of
   that quantity.

Besides the deck's own output, every deck gets one extra table on the
computational grid with the integral wave parameters (Hs, periods,
directions, spreading, wave length, orbital velocity, depth, breaking
fraction, set-up), at the deck's own output times, so that every deck is
compared on the same quantities. The number of iterations is taken from
PRINT.

Tolerances (change them with --tol NAME=VALUE):

    height     1 mm      Hsig, Hswell, Hrms, depth, water level, set-up
    period     0.01 s    Tm01, Tm02, Tm-1,0, smoothed peak period, ...
    angle      0.1 deg   mean direction and directional spreading;
                         directions are compared as angles (359 and 1 are 2 apart)
    relative   1e-3      every other quantity, spectra and source terms,
                         relative to the largest absolute value of that
                         quantity in the file
    binned               RTp and PDir lie on a frequency or direction bin and
                         can jump a whole bin for a tiny change; only the
                         number of points where they differ is reported

A difference within tolerance is a difference of rounding size; the speed
rule in AGENTS.md says such a change goes in. A difference beyond it is not
by itself wrong: it asks for a judgement against the convergence error of
the deck (AGENTS.md, "Speed work").

With --noise the check also builds the base with fused multiply-add
(-mfma -mavx2 -ffp-contract=fast). That build solves the same equations and
only rounds differently. For a deck beyond tolerance it is run as well, and
every difference of the candidate is set beside the difference that this
change of rounding alone gives against the base. The measure is the rms
over the points: the largest difference lies at one point and jumps from
one sample of rounding to the next, the rms hardly. A deck whose
differences have an rms of at most 1.5 times that of the noise build is
reported as "within rounding noise": the change moves the result no further
than a change of rounding does, which is what decks that do not settle
show. The noise build is one sample of rounding, so this is a yardstick for
the judgement, not a proof; it needs a processor with FMA and AVX2.

Exit code: 0 when everything is identical or within tolerance, 1 on a hard
failure (build, CTest, a crash, missing output, NaN, or output that depends
on the thread count), 2 when some output differs from the base by more than
its tolerance or the number of iterations changed.

Usage:
    python3 scripts/quick_check.py                  # working tree against HEAD
    python3 scripts/quick_check.py --base main      # a branch against main
    python3 scripts/quick_check.py --decks sphys,voordelta --threads 1,2,4,6
    python3 scripts/quick_check.py --noise          # with the rounding-noise yardstick

The base build is kept in build-quick/base-<commit>/ and reused.
A JSON report with every hash and difference is written to the work
directory.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import io
from dataclasses import dataclass, field
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parent.parent
COMPILER = "/usr/bin/gfortran-16"
#  The two slowest CTest entries (about 80 s together); the gates run them.
CTEST_EXCLUDE = "^(coarse_init|freeze)$"
SOURCE_PATHS = ["src", "CMakeLists.txt", "cmake"]
#  Flags of the noise build: the same source, rounded differently.
NOISE_FLAGS = "-mfma -mavx2 -ffp-contract=fast"
#  A difference is within the noise when its rms is at most this many times
#  the rms of the noise build. On 28 November 2026 5e6a049 against its parent
#  gave 0.9 to 1.15 times the noise rms on five of the eight decks.
NOISE_RMS_FACTOR = 1.5


@dataclass
class Deck:
    name: str
    directory: str
    command_file: str


DECKS = [
    Deck("sphys", "examples/testmodels/sphys", "INPUT"),
    Deck("sq", "examples/testmodels/sq", "INPUT"),
    Deck("current", "examples/current", "current_box.swn"),
    Deck("spherical", "examples/spherical", "spherical.swn"),
    Deck("st6", "examples/source_terms_st6", "st6_testpoints.swn"),
    Deck("nonstat_regular", "examples/nonstationary/regular", "nonstationary_regular.swn"),
    Deck("nonstat_unstructured", "examples/nonstationary/unstructured",
         "nonstationary_unstructured.swn"),
    Deck("voordelta", "examples/voordelta", "voordelta.swn"),
]

#  The extra table every deck gets on its computational grid.
QC_TABLE = "quick_check_grid.tbl"
QC_QUANTITIES = ("XP YP HSIGN HSWELL TM01 TM02 TMM10 TPS RTP DIR PDIR DSPR "
                 "WLEN UBOT DEPTH QB SETUP")

DEFAULT_TOLERANCES = {"height": 0.001, "period": 0.01, "angle": 0.1, "relative": 1e-3}

#  Quantity classes by the column names SWAN writes in a table header and by
#  the keywords of a BLOCK command (both in upper case).
HEIGHT = {"HSIG", "HSIGN", "HS", "HSWELL", "HSWE", "HRMS", "DEPTH", "DEP", "WATLEV",
          "WATL", "SETUP", "BOTLEV", "BOTL"}
PERIOD = {"TM01", "TM02", "TM_10", "TMM10", "TPSMOO", "TPS", "PER", "PERIOD", "TMBOT",
          "TMBO", "TM02_"}
ANGLE = {"DIR", "DSPR", "DSPRDEGR", "PDIR_MEAN"}
CIRCULAR = {"DIR"}
BINNED = {"RTP", "RTPEAK", "PKDIR", "PDIR"}
KEYS = {"TIME", "TSEC", "XP", "YP", "X-P", "Y-P", "LON", "LAT"}

EXCEPTION_VALUES = (-9.0, -99.0, -999.0, -9999.0, -99999.0)
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?|NaN|nan|\*{3,}")
#  Files a run writes that are not results.
NOT_RESULTS = {"INPUT", "PRINT", "Errfile", "norm_end", "swaninit"}


def classify(name: str) -> str:
    upper = name.upper()
    if upper in KEYS:
        return "key"
    if upper in BINNED:
        return "binned"
    if upper in HEIGHT:
        return "height"
    if upper in PERIOD:
        return "period"
    if upper in ANGLE:
        return "angle"
    return "relative"


# ---------------------------------------------------------------- parsing

def numbers(text: str) -> list[float]:
    values = []
    for token in NUMBER.findall(text):
        if token.startswith("*") or token.lower() == "nan":
            values.append(math.nan)
        else:
            values.append(float(token.replace("D", "E").replace("d", "e")))
    return values


def parse_table(text: str) -> tuple[list[str], list[list[float]]] | None:
    """A SWAN TABLE with HEADER: the column names are the first '%' line that
    holds only names, the rows are the lines without '%'."""
    names: list[str] = []
    rows: list[list[float]] = []
    for line in text.splitlines():
        if line.startswith("%"):
            words = line[1:].split()
            if not names and words and all(re.fullmatch(r"[A-Za-z][\w\-]*", w) for w in words):
                names = words
            continue
        if line.strip():
            rows.append(numbers(line))
    if not names or not rows or any(len(r) != len(names) for r in rows):
        return None
    return names, rows


def numeric_rows(text: str) -> dict[int, list[list[float]]]:
    """The lines that hold only numbers, grouped by their number of columns.
    In a SWAN spectral file the integers after FACTOR are multiplied by it."""
    groups: dict[int, list[list[float]]] = {}
    factor, expect_factor = 1.0, False
    for line in text.splitlines():
        words = line.split()
        if not words:
            continue
        if words[0].upper() == "FACTOR":
            expect_factor = True
            continue
        values = numbers(line)
        if len(values) != len(words):
            factor = 1.0
            continue
        if expect_factor and len(values) == 1:
            factor, expect_factor = values[0], False
            continue
        groups.setdefault(len(values), []).append([v * factor for v in values])
    return groups


def deck_commands(text: str) -> list[str]:
    """The commands of a deck, with continuation lines joined."""
    commands, current = [], ""
    for raw in text.splitlines():
        line = raw.split("$")[0].rstrip()
        if not line.strip():
            continue
        if line.endswith("&") or line.endswith("_"):
            current += line[:-1] + " "
            continue
        commands.append((current + line).strip())
        current = ""
    if current:
        commands.append(current.strip())
    return commands


def block_quantities(deck_text: str) -> dict[str, tuple[list[str], bool]]:
    """For every BLOCK file of the deck: its quantities, and whether it is
    written at several times."""
    result = {}
    for command in deck_commands(deck_text):
        if not re.match(r"^BLOC?K?\b", command, re.IGNORECASE):
            continue
        quoted = re.findall(r"'([^']*)'", command)
        if len(quoted) < 2:
            continue
        rest = command.split("'" + quoted[1] + "'", 1)[1].split()
        quantities, timed, skip = [], False, 0
        for word in rest:
            upper = word.upper()
            if skip:
                skip -= 1
                continue
            if upper.startswith("LAY"):
                skip = 1
                continue
            if upper.startswith("OUT"):
                timed = True
                break
            if NUMBER.fullmatch(word) or upper in ("HEADER", "NOHEADER", "HEAD", "NOHEAD"):
                continue
            quantities.append(upper)
        result[quoted[1]] = (quantities, timed)
    return result


def output_times(deck_text: str) -> str:
    """The OUTPUT time specification of the deck's first timed output."""
    for command in deck_commands(deck_text):
        match = re.search(r"\bOUTPUT\s+(\S+\s+\S+\s+\S+)", command, re.IGNORECASE)
        if match and re.match(r"^(BLOC?K?|TAB\w*|SPEC\w*)\b", command, re.IGNORECASE):
            return " OUTPUT " + match.group(1)
    return ""


def with_quick_table(deck_text: str) -> str:
    times = output_times(deck_text)
    time_column = "TIME " if times else ""
    line = f"TABLE 'COMPGRID' HEADER '{QC_TABLE}' {time_column}{QC_QUANTITIES}{times}\n"
    match = None
    for match in re.finditer(r"^[ \t]*COMP\w*\b", deck_text, re.IGNORECASE | re.MULTILINE):
        pass
    if match is None:
        raise ValueError("deck has no COMPUTE command")
    return deck_text[:match.start()] + line + deck_text[match.start():]


def iterations(print_text: str) -> int:
    """Iterations in the run: the number of first sweeps."""
    return len(re.findall(r"^\s*iteration\s+\d+;\s*sweep\s+1\b", print_text, re.MULTILINE))


# ------------------------------------------------------------- comparison

@dataclass
class Difference:
    quantity: str
    kind: str
    max: float = 0.0
    rms: float = 0.0
    points: int = 0
    exceeded: int = 0
    tolerance: float = 0.0
    note: str = ""

    def within(self) -> bool:
        return self.exceeded == 0 and not self.note.startswith("structure")


def is_exception(value: float) -> bool:
    return any(abs(value - e) < 1e-6 for e in EXCEPTION_VALUES)


def compare_values(quantity: str, kind: str, a: list[float], b: list[float],
                   tolerances: dict[str, float], wet: list[bool] | None = None) -> Difference:
    diff = Difference(quantity, kind)
    if len(a) != len(b):
        diff.note = f"structure differs: {len(a)} against {len(b)} values"
        diff.exceeded = 1
        return diff
    pairs = [(x, y) for i, (x, y) in enumerate(zip(a, b)) if wet is None or wet[i]]
    if kind == "relative":
        scale = max((abs(y) for x, y in pairs if not is_exception(y) and not math.isnan(y)),
                    default=0.0)
        diff.tolerance = tolerances["relative"] * scale
    elif kind == "binned":
        diff.tolerance = 0.01
    else:
        diff.tolerance = tolerances[kind]
    total = 0.0
    for x, y in pairs:
        if is_exception(x) and is_exception(y) and x == y:
            continue
        if is_exception(x) != is_exception(y):
            diff.exceeded += 1
            diff.note = "a point is dry or undefined in one run only"
            continue
        delta = abs(x - y)
        if quantity.upper() in CIRCULAR:
            delta = min(delta, 360.0 - delta) if delta <= 360.0 else delta
        diff.points += 1
        total += delta * delta
        diff.max = max(diff.max, delta)
        if delta > diff.tolerance * (1 + 1e-9):
            diff.exceeded += 1
    diff.rms = math.sqrt(total / diff.points) if diff.points else 0.0
    if kind == "binned":
        if diff.exceeded:
            diff.note = f"{diff.exceeded} of {diff.points} points on another bin"
        diff.exceeded = 0
    return diff


def within_noise(candidate: Difference, noise: Difference | None) -> bool:
    """True when a difference beyond tolerance is no larger than the rounding noise.

    `candidate` is the difference between the candidate and the base, `noise`
    that between the noise build and the base for the same quantity; they are
    compared by their rms over the points. A difference in structure is never
    noise; a point that is dry in one run only counts as noise when the noise
    build has such points as well.
    """
    if candidate.within():
        return True
    if noise is None or candidate.note.startswith("structure"):
        return False
    if candidate.note.startswith("a point is dry") and not noise.note.startswith("a point is dry"):
        return False
    return candidate.rms <= NOISE_RMS_FACTOR * noise.rms * (1 + 1e-9)


def iterations_within_noise(candidate: int, base: int, noise: int) -> bool:
    """True when the iteration count moves no further than in the noise build."""
    return abs(candidate - base) <= abs(noise - base)


def compare_file(name: str, a_text: str, b_text: str, blocks: dict,
                 tolerances: dict[str, float]) -> list[Difference]:
    table_a, table_b = parse_table(a_text), parse_table(b_text)
    if table_a and table_b:
        names_a, rows_a = table_a
        names_b, rows_b = table_b
        if names_a != names_b or len(rows_a) != len(rows_b):
            return [Difference(name, "table", exceeded=1,
                               note="structure differs: other columns or rows")]
        wet = None
        hsig = next((i for i, n in enumerate(names_a) if n.upper() in ("HSIG", "HS")), None)
        if hsig is not None:
            wet = [not (is_exception(ra[hsig]) and is_exception(rb[hsig]))
                   for ra, rb in zip(rows_a, rows_b)]
        result = []
        for i, column in enumerate(names_a):
            kind = classify(column)
            a = [r[i] for r in rows_a]
            b = [r[i] for r in rows_b]
            if kind == "key":
                if a != b:
                    result.append(Difference(column, "key", exceeded=1,
                                             note="structure differs: other times or positions"))
                continue
            result.append(compare_values(column, kind, a, b, tolerances, wet))
        return result
    a, b = numbers(a_text), numbers(b_text)
    quantities, timed = blocks.get(name, ([], False))
    if len(quantities) == 1:
        return [compare_values(quantities[0], classify(quantities[0]), a, b, tolerances)]
    if len(quantities) > 1 and not timed and len(a) == len(b) and len(a) % len(quantities) == 0:
        size = len(a) // len(quantities)
        return [compare_values(q, classify(q), a[k * size:(k + 1) * size],
                               b[k * size:(k + 1) * size], tolerances)
                for k, q in enumerate(quantities)]
    rows_a, rows_b = numeric_rows(a_text), numeric_rows(b_text)
    if {k: len(v) for k, v in rows_a.items()} != {k: len(v) for k, v in rows_b.items()}:
        return [Difference(name, "relative", exceeded=1,
                           note="structure differs: other numeric rows")]
    result = []
    for width in sorted(rows_a):
        for column in range(width):
            label = name if width == 1 else f"{name} column {column + 1} of {width}"
            result.append(compare_values(label, "relative",
                                         [r[column] for r in rows_a[width]],
                                         [r[column] for r in rows_b[width]], tolerances))
    return result


# ------------------------------------------------------------------ build

def run(command: list[str], **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run(command, text=True, **kwargs)


def cache_value(build: Path, key: str) -> str | None:
    cache = build / "CMakeCache.txt"
    if not cache.is_file():
        return None
    for line in cache.read_text(errors="replace").splitlines():
        if line.startswith(key + ":"):
            return line.split("=", 1)[1]
    return None


def configure(source: Path, build: Path, like: Path | None, jobs: int,
              extra_flags: str = "") -> None:
    options = {"CMAKE_Fortran_COMPILER": COMPILER, "CMAKE_BUILD_TYPE": "Release",
               "OPENMP": "ON"}
    if like is not None:
        for key in ("CMAKE_Fortran_COMPILER", "CMAKE_BUILD_TYPE", "SWAN_LTO",
                    "CMAKE_Fortran_FLAGS", "SWAN_NATIVE"):
            value = cache_value(like, key)
            if value is not None:
                options[key] = value
    if extra_flags:
        options["CMAKE_Fortran_FLAGS"] = (options.get("CMAKE_Fortran_FLAGS", "") + " "
                                          + extra_flags).strip()
    arguments = ["cmake", "-S", str(source), "-B", str(build), "-G", "Ninja"]
    arguments += [f"-D{k}={v}" for k, v in options.items()]
    if run(arguments, capture_output=True).returncode != 0:
        raise SystemExit(f"quick check: configuring {build} failed")


def build(build_dir: Path, jobs: int) -> bool:
    result = run(["cmake", "--build", str(build_dir), "-j", str(jobs)], capture_output=True)
    if result.returncode != 0:
        print(result.stdout[-4000:], result.stderr[-4000:], sep="\n")
    return result.returncode == 0


def git(*arguments: str) -> str:
    return run(["git", *arguments], cwd=REPOSITORY, capture_output=True, check=True).stdout.strip()


def source_changed(base: str) -> bool:
    if run(["git", "diff", "--quiet", base, "--", *SOURCE_PATHS], cwd=REPOSITORY).returncode:
        return True
    return bool(git("ls-files", "--others", "--exclude-standard", "--", *SOURCE_PATHS))


def cpu_has_fma() -> bool:
    try:
        flags = Path("/proc/cpuinfo").read_text().split()
    except OSError:
        return False
    return "fma" in flags and "avx2" in flags


def base_executable(base_sha: str, candidate_build: Path, jobs: int, noise: bool = False) -> Path:
    root = REPOSITORY / "build-quick" / f"base-{base_sha[:12]}"
    source, build_dir = root / "src", root / ("build-noise" if noise else "build")
    if not (source / "CMakeLists.txt").is_file():
        print(f"quick check: unpacking {base_sha[:12]} into {source}")
        source.mkdir(parents=True, exist_ok=True)
        archive = subprocess.run(["git", "archive", base_sha], cwd=REPOSITORY,
                                 capture_output=True, check=True).stdout
        with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
            tar.extractall(source, filter="data")
    what = "noise build of the base" if noise else "base"
    if not (build_dir / "CMakeCache.txt").is_file():
        print(f"quick check: configuring the {what} (once per base commit)")
        configure(source, build_dir, candidate_build, jobs, NOISE_FLAGS if noise else "")
    print(f"quick check: building the {what} {base_sha[:12]}")
    if not build(build_dir, jobs):
        raise SystemExit(f"quick check: the {what} does not build")
    return build_dir / "bin" / "swan.exe"


# ------------------------------------------------------------------- runs

@dataclass
class Run:
    hashes: dict[str, str] = field(default_factory=dict)
    texts: dict[str, str] = field(default_factory=dict)
    iterations: int = 0
    failure: str = ""

    def digest(self) -> str:
        joined = "".join(f"{k}:{v}\n" for k, v in sorted(self.hashes.items()))
        return hashlib.sha256(joined.encode()).hexdigest()


def run_deck(deck: Deck, executable: Path, threads: int, work: Path, timeout: int) -> Run:
    source = REPOSITORY / deck.directory
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    inputs = set()
    for item in source.iterdir():
        if item.is_file() and item.suffix not in (".py", ".md"):
            shutil.copy2(item, work / item.name)
            inputs.add(item.name)
    deck_text = (source / deck.command_file).read_text()
    (work / "INPUT").write_text(with_quick_table(deck_text))
    environment = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_PROC_BIND="false")
    result = Run()
    try:
        completed = subprocess.run([str(executable)], cwd=work, env=environment,
                                   capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        result.failure = f"no result within {timeout} s"
        return result
    print_text = (work / "PRINT").read_text(errors="replace") if (work / "PRINT").is_file() else ""
    result.iterations = iterations(print_text)
    if completed.returncode != 0:
        result.failure = f"exit code {completed.returncode}"
    elif re.search(r"\*\*\s*(Severe error|Terminating error)", print_text, re.IGNORECASE):
        result.failure = "SWAN reports a severe error in PRINT"
    for item in sorted(work.iterdir()):
        if item.name in inputs or item.name in NOT_RESULTS or not item.is_file():
            continue
        data = item.read_bytes()
        result.hashes[item.name] = hashlib.sha256(data).hexdigest()
        result.texts[item.name] = data.decode(errors="replace")
    if QC_TABLE not in result.hashes and not result.failure:
        result.failure = "the run wrote no output"
    for name, text in result.texts.items():
        if re.search(r"\bNaN\b|\*\*\*\*\*", text, re.IGNORECASE) and not result.failure:
            result.failure = f"NaN or overflow in {name}"
    return result


# ------------------------------------------------------------------- main

def format_number(value: float, kind: str) -> str:
    if kind == "height":
        return f"{value * 1000:.3g} mm"
    if kind == "period":
        return f"{value:.3g} s"
    if kind == "angle":
        return f"{value:.3g} deg"
    return f"{value:.3g}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--base", default="HEAD", help="commit to compare with (default HEAD)")
    parser.add_argument("--build", type=Path, default=REPOSITORY / "build-modernization-openmp",
                        help="OpenMP build directory of the working tree")
    parser.add_argument("--threads", default="1,4", help="thread counts (default 1,4)")
    parser.add_argument("--decks", help="comma-separated subset of: "
                        + ", ".join(d.name for d in DECKS))
    parser.add_argument("--tol", action="append", default=[], metavar="NAME=VALUE",
                        help="tolerance: height (m), period (s), angle (deg), relative")
    parser.add_argument("--work", type=Path, default=REPOSITORY / "build-quick" / "runs")
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    parser.add_argument("--timeout", type=int, default=300)
    parser.add_argument("--no-ctest", action="store_true")
    parser.add_argument("--noise", action="store_true",
                        help="set a difference beyond tolerance beside the rounding noise of an "
                             "FMA build of the base")
    arguments = parser.parse_args()

    tolerances = dict(DEFAULT_TOLERANCES)
    for item in arguments.tol:
        key, _, value = item.partition("=")
        if key not in tolerances:
            parser.error(f"unknown tolerance {key}")
        tolerances[key] = float(value)
    threads = [int(t) for t in arguments.threads.split(",")]
    decks = DECKS
    if arguments.decks:
        wanted = arguments.decks.split(",")
        decks = [d for d in DECKS if d.name in wanted]
        unknown = set(wanted) - {d.name for d in decks}
        if unknown:
            parser.error(f"unknown deck(s): {', '.join(sorted(unknown))}")

    base_sha = git("rev-parse", arguments.base)
    head = git("rev-parse", "--short=12", "HEAD")
    dirty = bool(git("status", "--porcelain", "--", *SOURCE_PATHS))
    candidate_name = f"{head}{' + uncommitted changes' if dirty else ''}"
    print(f"quick check: candidate {candidate_name}, base {base_sha[:12]}")
    print("tolerances: height {height} m, period {period} s, angle {angle} deg, "
          "relative {relative}".format(**tolerances))

    build_dir = arguments.build.resolve()
    if not (build_dir / "CMakeCache.txt").is_file():
        print(f"quick check: configuring {build_dir} (once)")
        configure(REPOSITORY, build_dir, None, arguments.jobs)
    if not build(build_dir, arguments.jobs):
        print("FAIL: the working tree does not build")
        return 1
    if cache_value(build_dir, "OPENMP") != "ON":
        print(f"note: {build_dir} is not an OpenMP build; the thread counts are not checked")
    candidate_exe = build_dir / "bin" / "swan.exe"

    failed = False
    if not arguments.no_ctest:
        ctest = run(["ctest", "--test-dir", str(build_dir), "-j", str(arguments.jobs),
                     "-E", CTEST_EXCLUDE, "--output-on-failure"], capture_output=True)
        summary = [l for l in ctest.stdout.splitlines() if "tests passed" in l]
        print(f"ctest: {summary[-1].strip() if summary else 'no summary'}"
              f" (coarse_init and freeze left to the gates)")
        if ctest.returncode != 0:
            print(ctest.stdout[-6000:])
            failed = True

    compare_base = source_changed(base_sha)
    base_exe = base_executable(base_sha, build_dir, arguments.jobs) if compare_base else None
    if not compare_base:
        print("quick check: the source equals the base; no base runs")
    noise_exe = None
    if arguments.noise and compare_base:
        if not cpu_has_fma():
            print("FAIL: --noise needs a processor with FMA and AVX2")
            return 1
        noise_exe = base_executable(base_sha, build_dir, arguments.jobs, noise=True)

    work = arguments.work.resolve()
    report = {"candidate": candidate_name, "base": base_sha, "tolerances": tolerances,
              "threads": threads, "decks": {}}
    beyond = False
    beyond_noise = False
    print()
    print(f"{'deck':22s} {'threads':10s} {'output hash cand / base':29s} "
          f"{'iterations':12s} verdict")
    for deck in decks:
        runs = {t: run_deck(deck, candidate_exe, t, work / deck.name / f"cand-{t}",
                            arguments.timeout) for t in threads}
        top = threads[-1]
        cand = runs[top]
        entry = {"files": {k: {"candidate": v} for k, v in cand.hashes.items()},
                 "iterations": {"candidate": cand.iterations}}
        problems = [f"{t} threads: {r.failure}" for t, r in runs.items() if r.failure]
        same_threads = all(r.hashes == cand.hashes for r in runs.values())
        if not same_threads:
            odd = sorted({n for r in runs.values() for n in r.hashes
                          if r.hashes.get(n) != cand.hashes.get(n)})
            problems.append("output depends on the thread count: " + ", ".join(odd))
        thread_text = "identical" if same_threads else "DIFFERS"
        hash_text = f"{cand.digest()[:12]} / -"
        iteration_text = f"{cand.iterations or '-'}"
        verdict, details = "", []
        if compare_base and not problems:
            base = run_deck(deck, base_exe, top, work / deck.name / "base", arguments.timeout)
            entry["iterations"]["base"] = base.iterations
            hash_text = f"{cand.digest()[:12]} / {base.digest()[:12]}"
            iteration_text = (f"{cand.iterations} / {base.iterations}"
                              if cand.iterations or base.iterations else "-")
            if base.failure:
                verdict = f"base run failed ({base.failure})"
            elif cand.hashes == base.hashes:
                verdict = "identical"
            else:
                exceeded = cand.iterations != base.iterations
                beyond_lines = []    # (index in details, file, difference) beyond tolerance
                blocks = block_quantities((REPOSITORY / deck.directory /
                                           deck.command_file).read_text())
                for name in sorted(set(cand.hashes) | set(base.hashes)):
                    entry["files"].setdefault(name, {})["base"] = base.hashes.get(name)
                    if cand.hashes.get(name) == base.hashes.get(name):
                        continue
                    if name not in cand.texts or name not in base.texts:
                        details.append(f"{name}: written by one run only")
                        beyond_lines.append((len(details) - 1, name, None))
                        exceeded = True
                        continue
                    for d in compare_file(name, cand.texts[name], base.texts[name],
                                          blocks, tolerances):
                        entry["files"][name].setdefault("quantities", {})[d.quantity] = {
                            "kind": d.kind, "max": d.max, "rms": d.rms,
                            "tolerance": d.tolerance, "exceeded": d.exceeded, "note": d.note}
                        if d.max == 0 and not d.note and d.exceeded == 0:
                            continue
                        mark = "ok " if d.within() else "OUT"
                        text = (f"{mark} {name}: {d.quantity} max "
                                f"{format_number(d.max, d.kind)} rms "
                                f"{format_number(d.rms, d.kind)} (tolerance "
                                f"{format_number(d.tolerance, d.kind)})")
                        if d.exceeded:
                            text += f", {d.exceeded} points beyond"
                        if d.note:
                            text = f"{mark} {name}: {d.quantity}: {d.note}" if d.kind in (
                                "binned", "key", "table") or d.note.startswith("structure") \
                                else text + f"; {d.note}"
                        details.append(text)
                        if not d.within():
                            beyond_lines.append((len(details) - 1, name, d))
                        exceeded = exceeded or not d.within()
                if cand.iterations != base.iterations:
                    details.insert(0, f"OUT iterations {cand.iterations} against "
                                      f"{base.iterations}")
                verdict = "BEYOND TOLERANCE" if exceeded else "within tolerance"
                if exceeded and noise_exe is not None:
                    noise = run_deck(deck, noise_exe, top, work / deck.name / "noise",
                                     arguments.timeout)
                    noisy = not noise.failure
                    if noise.failure:
                        details.append(f"noise build failed ({noise.failure})")
                    noise_map = {}
                    for name in set(noise.texts) & set(base.texts):
                        if noise.hashes.get(name) != base.hashes.get(name):
                            for d in compare_file(name, noise.texts[name], base.texts[name],
                                                  blocks, tolerances):
                                noise_map[(name, d.quantity)] = d
                    #  The line on the iterations was put in front of the details above.
                    shift = 1 if cand.iterations != base.iterations else 0
                    for index, name, d in beyond_lines:
                        n = noise_map.get((name, d.quantity)) if d is not None else None
                        if d is not None:
                            shown = (f"rms {format_number(n.rms, d.kind)} max "
                                     f"{format_number(n.max, d.kind)}") if n is not None else "none"
                            details[index + shift] += f"; rounding noise {shown}"
                        noisy = noisy and d is not None and within_noise(d, n)
                    if cand.iterations != base.iterations:
                        details[0] += f" (noise build: {noise.iterations})"
                        noisy = noisy and iterations_within_noise(cand.iterations,
                                                                  base.iterations,
                                                                  noise.iterations)
                    entry["noise"] = {"iterations": noise.iterations, "within": noisy,
                                      "identical_to_base": noise.hashes == base.hashes}
                    if noise.hashes == base.hashes:
                        details.append("note: the noise build gave the output of the base")
                    verdict = ("beyond tolerance, within rounding noise" if noisy
                               else "BEYOND TOLERANCE and rounding noise")
                    beyond_noise = beyond_noise or not noisy
                beyond = beyond or exceeded
        if problems:
            verdict = "FAIL"
            failed = True
        elif not compare_base:
            verdict = "(no base run)"
        entry["verdict"] = verdict
        entry["problems"] = problems
        entry["details"] = details
        report["decks"][deck.name] = entry
        print(f"{deck.name:22s} {thread_text:10s} {hash_text:29s} {iteration_text:12s} {verdict}")
        for line in problems:
            print(f"    {line}")
        for line in details:
            print(f"    {line}")

    work.mkdir(parents=True, exist_ok=True)
    report_path = work / "quick-check.json"
    report_path.write_text(json.dumps(report, indent=1))
    print(f"\nreport with every hash and difference: {report_path}")
    if failed:
        print("result: FAIL")
        return 1
    if beyond:
        print("result: differences beyond tolerance; judge them against the convergence "
              "error of the deck (AGENTS.md, 'Speed work')")
        if noise_exe is not None and not beyond_noise:
            print("        every one of them is within the rounding noise of the base "
                  "(one FMA build: a yardstick, not a proof)")
        return 2
    print("result: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
