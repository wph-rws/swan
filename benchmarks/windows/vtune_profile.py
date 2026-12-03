#!/usr/bin/env python3
"""Profile a Windows build of SWAN with Intel VTune, from WSL.

    EXE=$(python3 benchmarks/windows/build_commit.py HEAD --variant g --flags=-g)
    python3 benchmarks/windows/vtune_profile.py "$EXE" DECKDIR
    python3 benchmarks/windows/vtune_profile.py "$EXE" DECKDIR --collect threading
    python3 benchmarks/windows/vtune_profile.py "$EXE" DECKDIR --collect uarch-exploration
    python3 benchmarks/windows/vtune_profile.py --install

DECKDIR is a folder with the files of one deck; the command file is its
INPUT, the file given with --input, or its only .swn file. The script copies
the deck to a job folder under C:\\temp\\swan-win\\vtune-jobs, runs VTune
there through vtune_job.ps1, waits, and prints the summary. The job folder
keeps the result for the VTune window, summary.txt, functions.csv (time per
routine) and, for the analyses on hardware counters, events.csv.

hotspots (the default) and threading run with the rights of the user. The
analyses on hardware counters (uarch-exploration, memory-access,
performance-snapshot, or hotspots with --knob sampling-mode=hw) need
administrator rights. They go through the scheduled task \\SWAN\\VTune, which
runs them with those rights without asking. Set the task up once with
--install; Windows then asks for permission one time. What the task opens up
is explained in vtune_task_install.ps1.

The threads are pinned to performance cores (one per core) unless --no-pin
is given. A recording is a profile, not a timing; times come from
speed_suite.ps1. See doc/analysis-tools.md, "VTune under Windows".
"""

import argparse
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
WIN_ROOT = Path("/mnt/c/temp/swan-win")
JOBS = WIN_ROOT / "vtune-jobs"
SETUP = WIN_ROOT / "vtune-setup"
INSTALLED = Path("/mnt/c/ProgramData/swan-vtune/vtune_job.ps1")
TASK = r"\SWAN\VTune"
COLLECTS = ["hotspots", "threading", "uarch-exploration", "memory-access", "performance-snapshot"]
HARDWARE = {"uarch-exploration", "memory-access", "performance-snapshot"}


def log(*args):
    print(*args, file=sys.stderr, flush=True)


def win(path):
    return subprocess.run(["wslpath", "-w", str(path)], check=True, text=True,
                          capture_output=True).stdout.strip()


def windows(cmd, **kw):
    """Run a Windows program from a folder on C:, as cmd.exe wants."""
    return subprocess.run(cmd, cwd="/mnt/c", text=True, capture_output=True, **kw)


def stage_scripts():
    SETUP.mkdir(parents=True, exist_ok=True)
    for name in ("vtune_job.ps1", "vtune_task_install.ps1"):
        shutil.copyfile(HERE / name, SETUP / name)


def task_exists():
    return windows(["schtasks.exe", "/query", "/tn", TASK]).returncode == 0


def install():
    stage_scripts()
    marker = SETUP / "installed.txt"
    marker.unlink(missing_ok=True)
    script = win(SETUP / "vtune_task_install.ps1")
    log("Windows asks for administrator permission once; answer the question on the screen.")
    windows(["powershell.exe", "-NoProfile", "-Command",
             "Start-Process powershell -Verb RunAs -Wait -ArgumentList "
             f"'-NoProfile -ExecutionPolicy Bypass -File \"{script}\"'"], timeout=600)
    if not marker.exists() or not task_exists():
        sys.exit("the task was not set up (permission refused, or the script failed)")
    log(f"task {TASK} set up: {marker.read_text().strip()}")


def make_job(args):
    deck = Path(args.deck).resolve()
    if args.input:
        command = deck / args.input
    elif (deck / "INPUT").exists():
        command = deck / "INPUT"
    else:
        swn = sorted(deck.glob("*.swn"))
        if len(swn) != 1:
            sys.exit(f"{deck}: give the command file with --input")
        command = swn[0]
    if not command.is_file():
        sys.exit(f"{command} not found")

    exe = args.exe if not args.exe.startswith("/") else win(args.exe)
    job = JOBS / f"{time.strftime('%Y%m%d-%H%M%S')}-{args.collect}"
    run = job / "run"
    shutil.copytree(deck, run)
    shutil.copyfile(command, run / "INPUT")
    spec = {"exe": exe, "collect": args.collect, "threads": args.threads,
            "knobs": args.knob, "pin": not args.no_pin}
    # written last and renamed, so the task never reads half a job
    (job / "job.json.tmp").write_text(json.dumps(spec, indent=1))
    (job / "job.json.tmp").rename(job / "job.json")
    return job


def wait_for(path, seconds):
    end = time.time() + seconds
    while time.time() < end:
        if path.exists():
            return True
        time.sleep(2)
    return False


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__.split("\n\n", 1)[1])
    p.add_argument("exe", nargs="?", help="swan.exe under C:\\temp\\swan-win (Windows or WSL path)")
    p.add_argument("deck", nargs="?", help="folder with the deck")
    p.add_argument("--input", help="command file in the deck folder (default INPUT or the only .swn)")
    p.add_argument("--collect", choices=COLLECTS, default="hotspots")
    p.add_argument("--threads", type=int, default=4, help="OpenMP threads, 1 to 6 (4)")
    p.add_argument("--knob", action="append", default=[], help="VTune knob name=value, may be repeated")
    p.add_argument("--no-pin", action="store_true", help="do not pin the threads to performance cores")
    p.add_argument("--elevated", action="store_true", help="run through the task even if not needed")
    p.add_argument("--timeout", type=int, default=3600, help="seconds to wait for the job (3600)")
    p.add_argument("--install", action="store_true", help="set up the scheduled task (asks once)")
    args = p.parse_args()

    if args.install:
        install()
        if not args.exe:
            return
    if not args.exe or not args.deck:
        p.error("give the program and the deck folder")
    if not 1 <= args.threads <= 6:
        p.error("--threads must be 1 to 6")

    elevated = args.elevated or args.collect in HARDWARE or "sampling-mode=hw" in args.knob
    stage_scripts()
    job = make_job(args)
    log(f"job {win(job)}: {args.collect}, {args.threads} threads"
        + (", with administrator rights" if elevated else ""))

    if elevated:
        if not task_exists():
            sys.exit(f"the task {TASK} is not set up; run this script once with --install")
        if not INSTALLED.exists() or INSTALLED.read_bytes() != (HERE / "vtune_job.ps1").read_bytes():
            log("warning: the task runs an older vtune_job.ps1; run --install again to update it")
        windows(["schtasks.exe", "/run", "/tn", TASK])
        if not wait_for(job / "started.txt", 30):
            # the task may have been finishing a previous job and ignored the start
            windows(["schtasks.exe", "/run", "/tn", TASK])
    else:
        ps = windows(["powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                      win(SETUP / "vtune_job.ps1"), "-JobDir", win(job)], timeout=args.timeout)
        if not (job / "done.txt").exists():
            sys.exit(f"vtune_job.ps1 stopped without a result:\n{ps.stdout}{ps.stderr}")

    if not wait_for(job / "done.txt", args.timeout):
        sys.exit(f"no result after {args.timeout} s; see {win(job)}")
    outcome = (job / "done.txt").read_text(errors="replace").strip()
    summary = job / "summary.txt"
    if summary.exists():
        text = summary.read_text(errors="replace").split("Collection and Platform Info")[0]
        lines = [l for l in text.splitlines() if l.strip() and "vtune: " not in l]
        print("\n".join(lines[:40]))
    print(f"job folder: {win(job)}  (exit {outcome})")
    if outcome != "0":
        log((job / "vtune.log").read_text(errors="replace")[-2000:] if (job / "vtune.log").exists() else "")
        sys.exit(1)


if __name__ == "__main__":
    main()
