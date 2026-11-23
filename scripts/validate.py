#!/usr/bin/env python3
"""Compare SWAN with measurements: the optional validation suite.

The other gates ask whether the code does what it did before (CTest
references), what upstream does (the delta gate) or what an analytical
solution says (examples/official_cases). This suite asks a different
question: does SWAN come close to what was measured in the field? It runs one
or more SWAN builds over the cases in validation/cases/, compares the result
with the observations of each case, and puts the scores next to the scores
recorded in validation/baselines/.

Cases are data, not code: a JSON manifest says where the input comes from,
which decks to run, which observation belongs to which output point, and how
far the scores may move. The suite is not part of the normal test run. The
cheap static half (are the manifests and baselines complete and consistent)
runs in pytest at every commit; the measured half runs on purpose:

    python3 scripts/validate.py --swan fork=build/bin/swan.exe \\
        --swan upstream=.upstream/build_O3_gfortran16.2.0/bin/swan.exe

The first --swan label is the build under test. Other labels are reference
builds: they are run and reported side by side, so that a score can be read
against what upstream or the operational binary achieves on the same case.

Exit status: 0 when every case that ran passes, 1 when a case fails, 2 when
the input is wrong. A case whose data are not available is reported as
SKIPPED and makes the exit status 3 with --require-all, so that a release
check cannot pass by skipping everything.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parent.parent
CASES = REPOSITORY / "validation" / "cases"
BASELINES = REPOSITORY / "validation" / "baselines"
QUANTITIES = ("Hm0", "Tm01", "Tm-1,0")
ROLES = ("score", "boundary")
POINTS_FILE = "valpt.loc"
SPECTRUM_FILE = "valpt.sp1"
# Output files a case archive may ship from the run that made it. They must be
# gone before a run starts, or a run that fails would look like one that passed.
STALE = ("norm_end", "PRINT", "Errfile", "swaninit", SPECTRUM_FILE)


class ManifestError(Exception):
    pass


# ---------------------------------------------------------------- manifests


def load_case(path: Path) -> dict:
    case = json.loads(path.read_text(encoding="utf-8"))
    check_case(case, path.stem)
    return case


def check_case(case: dict, stem: str) -> None:
    """Refuse a manifest that cannot give an honest verdict."""

    def need(condition: bool, message: str) -> None:
        if not condition:
            raise ManifestError(f"{stem}: {message}")

    for key in ("name", "title", "purpose", "source", "points_file", "stations",
                "frequency_band", "observation_format", "runs", "acceptance"):
        need(key in case, f"missing field {key!r}")
    need(case["name"] == stem, "name must equal the file name")
    for source in sources(case):
        need(source.get("type") in ("download", "local", "repository"),
             "source.type must be download, local or repository")
        if source["type"] == "repository":
            need((REPOSITORY / source.get("path", "")).is_file(), f"repository file {source.get('path')} does not exist")
        elif source["type"] == "download":
            need(bool(re.fullmatch(r"[0-9a-f]{64}", source.get("sha256", ""))),
                 "a download needs its sha256")
            need(source.get("url", "").startswith("https://"), "a download needs an https url")
        else:
            need(bool(source.get("environment")), "local data need the environment variable that points to them")
    if "prepare" in case:
        need((REPOSITORY / case["prepare"]).is_file(), f"prepare script {case['prepare']} does not exist")
    need(isinstance(case.get("requires", []), list)
         and all(isinstance(m, str) and re.fullmatch(r"[A-Za-z_]\w*(\.[A-Za-z_]\w*)*", m) for m in case.get("requires", [])),
         "requires must be a list of Python module names")
    need(case["observation_format"] in OBSERVATION_READERS,
         f"unknown observation_format {case['observation_format']!r}")
    ids = [s["id"] for s in case["stations"]]
    need(len(ids) == len(set(ids)), "station ids must be unique")
    points = [s["point"] for s in case["stations"]]
    need(len(points) == len(set(points)), "two stations share an output point")
    need(all(s.get("role") in ROLES for s in case["stations"]), f"station role must be one of {ROLES}")
    need(any(s["role"] == "score" for s in case["stations"]), "no station is scored")
    low, high = case["frequency_band"]
    need(0 < low < high, "frequency_band must be [low, high] with 0 < low < high")
    runs = [r["id"] for r in case["runs"]]
    need(len(runs) == len(set(runs)), "run ids must be unique")
    for run in case["runs"]:
        need(bool(run.get("deck")) and all(isinstance(d, str) and d for d in decks(run)),
             f"run {run.get('id')} has no deck")
        unknown = set(run.get("observations", {})) - set(ids)
        need(not unknown, f"run {run['id']} observes unknown stations {sorted(unknown)}")
    for quantity, rule in case["acceptance"].items():
        need(quantity in QUANTITIES, f"acceptance for unknown quantity {quantity!r}")
        need({"rmse_max", "bias_max", "regression_tol"} <= set(rule),
             f"acceptance of {quantity} needs rmse_max, bias_max and regression_tol")
    for label, rules in case.get("deck_translation", {}).items():
        need(isinstance(rules, list) and all(len(r) == 2 for r in rules),
             f"deck_translation[{label}] must be a list of [pattern, replacement]")
    edits = case.get("deck_edits", [])
    need(isinstance(edits, list) and all(len(r) == 2 for r in edits),
         "deck_edits must be a list of [pattern, replacement]")


def sources(case: dict) -> list[dict]:
    """The input of a case: one source, or a list whose later members overlay the earlier ones."""
    source = case["source"]
    return source if isinstance(source, list) else [source]


def decks(run: dict) -> list[str]:
    """The decks of a run: one, or a chain of nested grids from coarse to fine."""
    return run["deck"] if isinstance(run["deck"], list) else [run["deck"]]


def load_baseline(name: str) -> dict | None:
    path = BASELINES / f"{name}.json"
    if not path.is_file():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def check_baseline(case: dict, baseline: dict) -> None:
    stem = case["name"]
    for key in ("measured", "subject", "versions"):
        if key not in baseline:
            raise ManifestError(f"baseline {stem}: missing field {key!r}")
    for key in ("date", "commit", "command"):
        if not baseline["measured"].get(key):
            raise ManifestError(f"baseline {stem}: measured.{key} is required to repeat the numbers")
    if baseline["subject"] not in baseline["versions"]:
        raise ManifestError(f"baseline {stem}: the subject {baseline['subject']!r} has no scores")
    for label, version in baseline["versions"].items():
        for key in ("build", "scores"):
            if key not in version:
                raise ManifestError(f"baseline {stem}: version {label} misses {key!r}")
        missing = set(case["acceptance"]) - set(version["scores"])
        if missing:
            raise ManifestError(f"baseline {stem}: version {label} has no scores for {sorted(missing)}")


# ----------------------------------------------------------------- the data


def case_data(case: dict, cache: Path) -> Path | None:
    """Return a directory with the complete input of the case, or None if absent.

    The sources are put in one directory, in order, so that a later source can
    add to an earlier one (an unstructured mesh next to the buoy data of the
    structured case). A case with a ``prepare`` script gets that directory
    turned into decks and observations by the script; the result is kept in
    the cache under a name made from the contents of the sources, the way
    each is unpacked, the script and the manifest (which the script reads),
    so that a change in any of them makes a new one.
    """
    fetched = []
    for source in sources(case):
        path = fetch(source, cache)
        if path is None:
            return None
        fetched.append((path, source))
    key = hashlib.sha256()
    for path, source in fetched:
        key.update(json.dumps(source, sort_keys=True).encode())
        key.update(source.get("sha256", "").encode() or content_key(path).encode())
    if "prepare" in case:
        key.update(sha256(REPOSITORY / case["prepare"]).encode())
        key.update(json.dumps(case, sort_keys=True).encode())
    target = cache / case["name"] / f"input-{key.hexdigest()[:16]}"
    if (target / ".complete").is_file():
        return target
    if target.exists():
        shutil.rmtree(target)
    raw = target.with_name(target.name + "-raw") if "prepare" in case else target
    if raw.exists():
        shutil.rmtree(raw)
    raw.mkdir(parents=True)
    for path, source in fetched:
        unpack(path, raw, source.get("strip", 0))
    if "prepare" in case:
        print(f"  preparing the input with {case['prepare']}")
        completed = subprocess.run([sys.executable, "-I", str(REPOSITORY / case["prepare"]), str(raw), str(target)],
                                   capture_output=True, text=True)
        if completed.returncode != 0:
            raise RuntimeError(f"{case['prepare']} failed:\n{completed.stdout}{completed.stderr}")
        shutil.rmtree(raw)
    (target / ".complete").write_text("")
    return target


def fetch(source: dict, cache: Path) -> Path | None:
    """The file or directory of one source; a download is checked against its sha256."""
    if source["type"] == "repository":  # a small extract committed with the case
        return REPOSITORY / source["path"]
    if source["type"] == "local":
        root = os.environ.get(source["environment"])
        if not root:
            return None
        path = Path(root) / source.get("path", "")
        return path if path.exists() else None
    target = cache / (source.get("file") or Path(source["url"].split("?")[0]).name)
    if target.is_file() and sha256(target) == source["sha256"]:
        return target
    cache.mkdir(parents=True, exist_ok=True)
    print(f"  downloading {source['url']}")
    partial = target.with_name(target.name + ".part")
    digest = hashlib.sha256()
    # Some data servers refuse a client without a browser-like name.
    request = urllib.request.Request(source["url"], headers={"User-Agent": "Mozilla/5.0 (swan-validation)"})
    with urllib.request.urlopen(request, timeout=120) as response, partial.open("wb") as out:
        while chunk := response.read(1 << 20):
            digest.update(chunk)
            out.write(chunk)
    if digest.hexdigest() != source["sha256"]:
        partial.unlink()
        raise RuntimeError(f"sha256 of {source['url']} is {digest.hexdigest()}, the manifest says {source['sha256']}")
    partial.replace(target)
    return target


def unpack(path: Path, directory: Path, strip: int) -> None:
    """Add one source to a directory: a tar archive is extracted, a directory or file copied."""
    if path.is_dir():
        shutil.copytree(path, directory, dirs_exist_ok=True)
    elif tarfile.is_tarfile(path):
        with tarfile.open(path) as archive:
            for member in archive.getmembers():
                parts = Path(member.name).parts[strip:]
                if not parts or member.issym() or member.islnk() or ".." in parts or Path(member.name).is_absolute():
                    continue
                member.name = str(Path(*parts))
                archive.extract(member, directory, filter="data")
    else:
        shutil.copyfile(path, directory / path.name)


def content_key(path: Path) -> str:
    """What a source without a checksum in the manifest holds: the name and
    SHA-256 of a file, or for a directory the name, size and time of every
    file in it. Symbolic links are followed, as unpack() follows them when it
    copies, so a changed file behind a link changes the key."""
    if path.is_file():
        return f"{path.name}\t{sha256(path)}"
    entries = []
    for root, _, files in os.walk(path, followlinks=True):
        for name in files:
            f = Path(root) / name
            info = f.stat()  # follows a link to the file behind it
            entries.append(f"{f.relative_to(path)}\t{info.st_size}\t{info.st_mtime_ns}")
    return hashlib.sha256("\n".join(sorted(entries)).encode()).hexdigest()


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage(data: Path, directory: Path) -> None:
    """Put a fresh copy of the case input in an empty directory."""
    if directory.exists():
        shutil.rmtree(directory)
    shutil.copytree(data, directory, ignore=shutil.ignore_patterns(".complete"))


# ------------------------------------------------------------- running SWAN


def prepare_deck(text: str, rules: list[list[str]], used: set[str] | None = None) -> str:
    """Translate the deck for one build and add the spectral output we read.

    A translation rule applies where it matches. The patterns that matched are
    added to ``used``, so that the caller can refuse a rule that matches no
    deck of the case at all (a rule that silently does nothing hides a typo).
    """
    for pattern, replacement in rules:
        text, count = re.subn(pattern, replacement, text, flags=re.MULTILINE)
        if count and used is not None:
            used.add(pattern)
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if re.match(r"\s*COMP", line, flags=re.IGNORECASE):
            extra = [f"POINTS 'VALPT' FILE '{POINTS_FILE}'",
                     f"SPEC 'VALPT' SPEC1D '{SPECTRUM_FILE}'"]
            return "\n".join(lines[:index] + extra + lines[index:]) + "\n"
    raise RuntimeError("deck has no COMPUTE command")


def run_swan(executable: str, directory: Path, deck: str | list[str], points: str,
             rules: list[list[str]], timeout: float, used: set[str]) -> dict:
    """Run one deck, or a chain of nested decks, and read the spectra at the points.

    In a chain every deck writes the spectra at all points; a point outside a
    grid gets no data there. Each point keeps the spectrum of the last (finest)
    grid that contains it.
    """
    chain = deck if isinstance(deck, list) else [deck]
    shutil.copyfile(directory / points, directory / POINTS_FILE)
    spectra: list | None = None
    seconds = 0.0
    for name in chain:
        outcome = run_one_deck(executable, directory, name, rules, timeout, used)
        if not outcome["ok"]:
            if len(chain) > 1:
                outcome["why"] = f"{name}: {outcome['why']}"
            return outcome
        seconds += outcome["seconds"]
        found = read_spec1d(directory / SPECTRUM_FILE)
        spectra = found if spectra is None else [new if new is not None else old for old, new in zip(spectra, found)]
    return {"ok": True, "seconds": seconds, "spectra": spectra}


def run_one_deck(executable: str, directory: Path, deck: str, rules: list[list[str]],
                 timeout: float, used: set[str]) -> dict:
    for name in STALE:
        (directory / name).unlink(missing_ok=True)
    try:
        (directory / "INPUT").write_text(prepare_deck((directory / deck).read_text(), rules, used))
    except (OSError, RuntimeError) as exc:
        return {"ok": False, "why": f"cannot prepare the deck: {exc}"}
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "1"))
    library = Path(executable).resolve().parent / "libraries"
    if library.is_dir():  # the RWS binaries ship their Intel run-time libraries
        env["LD_LIBRARY_PATH"] = f"{library}:{env.get('LD_LIBRARY_PATH', '')}"
    start = dt.datetime.now()
    try:
        completed = subprocess.run([executable], cwd=directory, env=env, timeout=timeout,
                                   capture_output=True, text=True)
        code = completed.returncode
    except subprocess.TimeoutExpired:
        return {"ok": False, "why": f"no result within {timeout:.0f} s"}
    seconds = (dt.datetime.now() - start).total_seconds()
    printed = (directory / "PRINT").read_text(errors="replace") if (directory / "PRINT").exists() else ""
    errors = sorted(set(re.findall(r"\*\* Error\s*:\s*(.*\S)", printed)))
    if code != 0 or not (directory / "norm_end").exists() or errors or not (directory / SPECTRUM_FILE).exists():
        why = f"exit status {code}" + (f", errors: {'; '.join(errors[:3])}" if errors else "")
        if not (directory / "norm_end").exists():
            why += ", no norm_end"
        return {"ok": False, "why": why}
    return {"ok": True, "seconds": seconds}


# --------------------------------------------------------------- spectra


def read_spec1d(path: Path) -> list[list[tuple[float, float]] | None]:
    """Read a SWAN SPEC1D file: per location a list of (f, E), or None (no data)."""
    lines = path.read_text().splitlines()
    index = 0

    def number_after(keyword: str) -> int:
        nonlocal index
        while not lines[index].startswith(keyword):
            index += 1
        index += 1
        return int(lines[index].split()[0])

    locations = number_after("LOCATIONS")
    frequencies_count = number_after("AFREQ")
    frequencies = [float(lines[index + 1 + k].split()[0]) for k in range(frequencies_count)]
    quantities = number_after("QUANT")
    exception = float(lines[index + 3].split()[0])
    index += 1 + 3 * quantities
    spectra: list[list[tuple[float, float]] | None] = []
    for _ in range(locations):
        while not (lines[index].startswith("LOCATION") or lines[index].startswith("NODATA")):
            index += 1
        if lines[index].startswith("NODATA"):
            spectra.append(None)
            index += 1
            continue
        values = [float(lines[index + 1 + k].split()[0]) for k in range(frequencies_count)]
        index += 1 + frequencies_count
        # SWAN writes the exception value for a frequency without energy (the
        # lowest bins before the swell arrives). A point that is dry or outside
        # the grid gets NODATA instead of LOCATION, so a LOCATION with the
        # exception value in every bin is a wet point without waves: a zero
        # spectrum, which on a finer grid also replaces a coarser one.
        spectra.append([(f, 0.0 if v == exception else v) for f, v in zip(frequencies, values)])
    return spectra


def read_two_columns(path: Path) -> list[tuple[float, float]]:
    rows = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) >= 2:
            rows.append((float(parts[0]), float(parts[1])))
    return rows


OBSERVATION_READERS = {"two-column-1d-spectrum": read_two_columns}


def mean_spectrum(spectra: list[list[tuple[float, float]]]) -> list[tuple[float, float]]:
    """Average records of one station; they must share their frequencies."""
    first = [f for f, _ in spectra[0]]
    for other in spectra[1:]:
        if [f for f, _ in other] != first:
            raise RuntimeError("records of one station have different frequencies")
    return [(f, sum(s[k][1] for s in spectra) / len(spectra)) for k, f in enumerate(first)]


def moments(spectrum: list[tuple[float, float]], band: tuple[float, float]) -> dict:
    """Moments m-1, m0, m1 over the band, by the trapezium rule.

    The spectrum is interpolated linearly at the band edges, so that model and
    observation, which have different frequency grids, cover the same band.
    """
    low, high = band
    points = []
    for (f1, e1), (f2, e2) in zip(spectrum, spectrum[1:]):
        for f, e in ((f1, e1), (f2, e2)):
            if low <= f <= high:
                points.append((f, e))
        for edge in (low, high):
            if f1 < edge < f2:
                points.append((edge, e1 + (e2 - e1) * (edge - f1) / (f2 - f1)))
    points = sorted(set(points))
    result = {"covered": len(points) >= 2}
    for name, power in (("m-1", -1), ("m0", 0), ("m1", 1)):
        total = 0.0
        for (f1, e1), (f2, e2) in zip(points, points[1:]):
            total += 0.5 * (e1 * f1 ** power + e2 * f2 ** power) * (f2 - f1)
        result[name] = total
    return result


def parameters(spectrum: list[tuple[float, float]], band: tuple[float, float]) -> dict:
    m = moments(spectrum, band)
    if not m["covered"]:  # no frequency of the spectrum in the band: no data
        return {q: math.nan for q in QUANTITIES}
    if m["m0"] <= 0:  # no waves in the band: the height is zero, the periods are undefined
        return {"Hm0": 0.0, "Tm01": math.nan, "Tm-1,0": math.nan}
    return {"Hm0": 4.0 * math.sqrt(m["m0"]), "Tm01": m["m0"] / m["m1"], "Tm-1,0": m["m-1"] / m["m0"]}


# ------------------------------------------------------------------ scores


def scores(pairs: list[tuple[float, float]]) -> dict:
    """Bias, root-mean-square error and scatter index of (model, observed) pairs."""
    pairs = [(m, o) for m, o in pairs if not (math.isnan(m) or math.isnan(o))]
    if not pairs:
        return {"n": 0}
    n = len(pairs)
    bias = sum(m - o for m, o in pairs) / n
    rmse = math.sqrt(sum((m - o) ** 2 for m, o in pairs) / n)
    mean_obs = sum(o for _, o in pairs) / n
    return {"n": n, "bias": bias, "rmse": rmse, "si": rmse / mean_obs if mean_obs else math.nan}


def verdict(case: dict, subject: dict, baseline: dict | None) -> list[str]:
    """The reasons why the build under test fails; empty means it passes."""
    failures = []
    recorded = None
    if baseline is not None:
        recorded = baseline["versions"][baseline["subject"]]["scores"]
    for quantity, rule in case["acceptance"].items():
        score = subject.get(quantity, {"n": 0})
        if score["n"] == 0:
            failures.append(f"{quantity}: no pairs of model and observation")
            continue
        if score["rmse"] > rule["rmse_max"]:
            failures.append(f"{quantity}: rmse {score['rmse']:.3f} above the limit {rule['rmse_max']}")
        if abs(score["bias"]) > rule["bias_max"]:
            failures.append(f"{quantity}: bias {score['bias']:+.3f} beyond the limit {rule['bias_max']}")
        if recorded is not None and score["rmse"] > recorded[quantity]["rmse"] + rule["regression_tol"]:
            failures.append(f"{quantity}: rmse {score['rmse']:.3f} is worse than the baseline "
                            f"{recorded[quantity]['rmse']:.3f} by more than {rule['regression_tol']}")
    return failures


# ------------------------------------------------------------------ a case


def missing_modules(case: dict) -> list[str]:
    """The Python modules of `requires` that the interpreter running the preparation cannot import."""
    missing = []
    for module in case.get("requires", []):
        found = subprocess.run([sys.executable, "-I", "-c", "import importlib, sys; importlib.import_module(sys.argv[1])",
                                module], capture_output=True)
        if found.returncode != 0:
            missing.append(module)
    return missing


def run_case(case: dict, builds: list[tuple[str, str]], cache: Path, work: Path, timeout: float,
             jobs: int = 1) -> dict:
    missing = missing_modules(case)
    if missing:  # before any download, which can be large
        packages = " ".join(missing)
        return {"status": "SKIPPED", "why": (
            f"the preparation needs the Python packages {', '.join(missing)}, which {sys.executable} cannot import "
            f"in isolated mode (-I, which leaves out packages installed with pip --user). Make a virtual "
            f"environment and run the validation with its Python: python3 -m venv ~/.venv-swan-validation && "
            f"~/.venv-swan-validation/bin/python -m pip install {packages} && "
            f"~/.venv-swan-validation/bin/python scripts/validate.py ...")}
    data = case_data(case, cache)
    if data is None:
        names = [s.get("environment") for s in sources(case) if s.get("environment")]
        return {"status": "SKIPPED", "why": f"data not available (set {', '.join(names)})"}
    band = tuple(case["frequency_band"])
    stations = {s["id"]: s for s in case["stations"]}
    observed = {}
    staged = data
    for run in case["runs"]:
        reader = OBSERVATION_READERS[case["observation_format"]]
        for station, files in run.get("observations", {}).items():
            if files:
                spectrum = mean_spectrum([reader(staged / f) for f in files])
                observed[(run["id"], station)] = parameters(spectrum, band)
    result = {"status": "PASS", "versions": {}}
    edits = case.get("deck_edits", [])
    def one_run(label: str, executable: str, run: dict, rules: list, used: set) -> tuple:
        directory = work / case["name"] / label / run["id"]
        stage(data, directory)
        return run, run_swan(executable, directory, run["deck"], case["points_file"], rules, timeout, used)

    # Every run of every build works in its own directory, so they may run side
    # by side (--jobs); the report keeps the order of --swan and of the runs.
    plan = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        for label, executable in builds:
            rules = edits + case.get("deck_translation", {}).get(label, [])
            used: set[str] = set()
            futures = [pool.submit(one_run, label, executable, run, rules, used) for run in case["runs"]]
            plan[label] = (executable, rules, used, futures)
        for label, _ in builds:
            executable, rules, used, futures = plan[label]
            modelled, failed = {}, []
            for future in futures:
                run, outcome = future.result()
                if not outcome["ok"]:
                    failed.append(f"{label} run {run['id']}: {outcome['why']}")
                    continue
                for station in stations.values():
                    spectrum = outcome["spectra"][station["point"] - 1]
                    if spectrum is not None:
                        modelled[(run["id"], station["id"])] = parameters(spectrum, band)
            for pattern, _ in rules:
                if pattern not in used:
                    kind = "deck edit" if [pattern, _] in edits else "deck translation"
                    failed.append(f"{label}: {kind} {pattern!r} matches no deck of the case")
            per_quantity = {}
            for quantity in QUANTITIES:
                pairs = [(modelled[key][quantity], observed[key][quantity])
                         for key in observed if key in modelled and stations[key[1]]["role"] == "score"]
                per_quantity[quantity] = scores(pairs)
            points = [{"run": run_id, "station": station, "observed": observed[(run_id, station)],
                       "model": modelled.get((run_id, station))}
                      for run_id, station in sorted(observed)]
            result["versions"][label] = {"build": build_identity(executable), "scores": per_quantity,
                                         "failed_runs": failed, "points": points}
    subject_label = builds[0][0]
    subject = result["versions"][subject_label]
    reasons = list(subject["failed_runs"])
    if not reasons:
        reasons = verdict(case, subject["scores"], load_baseline(case["name"]))
    if reasons:
        result["status"] = "FAIL"
    result["reasons"] = reasons
    return result


def shown(path: str) -> str:
    """A path as it goes into a committed baseline: relative, and without a home directory."""
    common = subprocess.run(["git", "-C", str(REPOSITORY), "rev-parse", "--path-format=absolute", "--git-common-dir"],
                            capture_output=True, text=True).stdout.strip()
    roots = [REPOSITORY] + ([Path(common).parent] if common else [])
    resolved = Path(path).resolve()
    for root in roots:
        try:
            return str(resolved.relative_to(root.resolve()))
        except ValueError:
            pass
    try:
        return str(Path("~") / resolved.relative_to(Path.home().resolve()))
    except ValueError:
        return resolved.name


def build_identity(executable: str) -> dict:
    """What a score was measured with: the binary hash and the compiler that made it."""
    path = Path(executable).resolve()
    identity = {"path": shown(executable), "sha256": sha256(path)[:16]}
    try:
        comment = subprocess.run(["readelf", "-p", ".comment", str(path)], capture_output=True,
                                 text=True, timeout=30).stdout
        compilers = sorted(set(re.findall(r"(GCC: \(.*?\) [\d.]+|Intel\(R\)[^\n]*?Version [\d.]+)", comment)))
        identity["compiler"] = "; ".join(compilers)
    except (OSError, subprocess.TimeoutExpired):
        pass
    return identity


# ---------------------------------------------------------------- reports


def report(case: dict, result: dict) -> str:
    lines = [f"## {case['name']}: {case['title']}", "", f"Status: **{result['status']}**"]
    if result["status"] == "SKIPPED":
        return "\n".join(lines + ["", result["why"], ""])
    for reason in result.get("reasons", []):
        lines.append(f"- {reason}")
    labels = list(result["versions"])
    lines += ["", "| quantity | " + " | ".join(f"{l} bias / rmse / SI" for l in labels) + " |",
              "|---|" + "---|" * len(labels)]
    for quantity in case["acceptance"]:
        cells = []
        for label in labels:
            s = result["versions"][label]["scores"][quantity]
            cells.append("no data" if s["n"] == 0 else f"{s['bias']:+.3f} / {s['rmse']:.3f} / {s['si']:.2f}")
        lines.append(f"| {quantity} | " + " | ".join(cells) + " |")
    lines += ["", "Hm0 per station (m), observed and modelled:", "",
              "| run | station | observed | " + " | ".join(labels) + " |", "|---|---|---|" + "---|" * len(labels)]
    for k, point in enumerate(result["versions"][labels[0]]["points"]):
        cells = []
        for label in labels:
            model = result["versions"][label]["points"][k]["model"]
            cells.append("-" if model is None else f"{model['Hm0']:.2f}")
        lines.append(f"| {point['run']} | {point['station']} | {point['observed']['Hm0']:.2f} | " + " | ".join(cells) + " |")
    return "\n".join(lines + [""])


def recorded_command() -> str:
    """The command line of this run, with its paths shown as in the baseline."""
    words = ["python3", "scripts/validate.py"]
    for word in sys.argv[1:]:
        label, sep, value = word.partition("=")
        if sep and value.startswith("/"):
            words.append(f"{label}={shown(value)}")
        elif word.startswith("/"):
            words.append(shown(word))
        else:
            words.append(word)
    return " ".join(words)


def write_baseline(case: dict, result: dict, command: str) -> Path:
    commit = subprocess.run(["git", "-C", str(REPOSITORY), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", str(REPOSITORY), "status", "--porcelain", "--", "src", "CMakeLists.txt"],
                           capture_output=True, text=True).stdout.strip()
    baseline = {
        "measured": {"date": dt.date.today().isoformat(), "commit": commit + ("-dirty" if dirty else ""),
                     "command": command},
        "subject": next(iter(result["versions"])),
        "versions": {label: {"build": v["build"], "scores": {q: v["scores"][q] for q in case["acceptance"]}}
                     for label, v in result["versions"].items()},
    }
    BASELINES.mkdir(parents=True, exist_ok=True)
    path = BASELINES / f"{case['name']}.json"
    path.write_text(json.dumps(baseline, indent=2) + "\n", encoding="utf-8")
    return path


# -------------------------------------------------------------------- main


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--swan", action="append", default=[], metavar="LABEL=PATH",
                        help="a SWAN build; the first one is the build under test")
    parser.add_argument("--case", action="append", help="run only these cases")
    parser.add_argument("--work-directory", type=Path, default=REPOSITORY / "build-validation-runs")
    parser.add_argument("--data-directory", type=Path,
                        default=Path(os.environ.get("SWAN_VALIDATION_DATA", Path.home() / ".cache" / "swan-validation")))
    parser.add_argument("--timeout", type=float, default=600.0, help="seconds per SWAN run")
    parser.add_argument("--jobs", type=int, default=1,
                        help="SWAN runs side by side, over all builds and runs of a case (each run stays on one thread)")
    parser.add_argument("--check-only", action="store_true", help="check manifests and baselines, run nothing")
    parser.add_argument("--update-baseline", action="store_true",
                        help="record the scores of this run as the new baseline")
    parser.add_argument("--require-all", action="store_true", help="a skipped case is an error")
    args = parser.parse_args(argv)

    try:
        cases = [load_case(p) for p in sorted(CASES.glob("*.json"))]
        for case in cases:
            baseline = load_baseline(case["name"])
            if baseline is not None:
                check_baseline(case, baseline)
    except (ManifestError, json.JSONDecodeError, KeyError) as exc:
        print(f"error: {exc}")
        return 2
    if args.case:
        unknown = set(args.case) - {c["name"] for c in cases}
        if unknown:
            print(f"error: unknown case(s) {sorted(unknown)}")
            return 2
        cases = [c for c in cases if c["name"] in args.case]
    if args.check_only:
        print(f"{len(cases)} validation case(s) consistent")
        return 0
    builds = []
    for item in args.swan:
        label, _, path = item.partition("=")
        if not label or not path or not Path(path).is_file():
            print(f"error: --swan needs LABEL=PATH to an existing file, got {item!r}")
            return 2
        if label in [b[0] for b in builds]:
            print(f"error: --swan label {label!r} is given twice; each build needs its own label")
            return 2
        builds.append((label, str(Path(path).resolve())))
    if not builds:
        print("error: give at least one --swan LABEL=PATH")
        return 2

    sections, statuses = [], []
    for case in cases:
        print(f"{case['name']}: {case['title']}")
        result = run_case(case, builds, args.data_directory, args.work_directory, args.timeout, args.jobs)
        statuses.append(result["status"])
        print(f"  {result['status']}" + "".join(f"\n  - {r}" for r in result.get("reasons", [])))
        sections.append(report(case, result))
        out = args.work_directory / case["name"]
        out.mkdir(parents=True, exist_ok=True)
        (out / "result.json").write_text(json.dumps(result, indent=2, default=str) + "\n")
        if args.update_baseline and result["status"] != "SKIPPED" and not result["versions"][builds[0][0]]["failed_runs"]:
            print(f"  baseline written to {write_baseline(case, result, recorded_command())}")
    args.work_directory.mkdir(parents=True, exist_ok=True)
    (args.work_directory / "report.md").write_text("# Validation against measurements\n\n" + "\n".join(sections))
    print(f"report: {args.work_directory / 'report.md'}")
    if "FAIL" in statuses and not args.update_baseline:
        return 1
    if args.require_all and "SKIPPED" in statuses:
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
