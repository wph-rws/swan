#!/usr/bin/env python3
"""Build a commit of this repository under Windows, from WSL.

The repository stays in WSL; Windows only gets a copy of the source of one
commit and builds it there with MSYS2 gfortran 16.2, CMake and Ninja. This is
what the timings under Windows, the speed suite and a VTune recording need:
a swan.exe of a known commit on the Windows disk.

    python3 benchmarks/windows/build_commit.py 10acd3a
    python3 benchmarks/windows/build_commit.py HEAD --kind serial
    python3 benchmarks/windows/build_commit.py main --kind mpi
    python3 benchmarks/windows/build_commit.py HEAD --variant g --flags=-g
    python3 benchmarks/windows/build_commit.py --worktree

For commit 10acd3a the source goes to C:\\temp\\swan-win\\10acd3a\\src
(git archive) and the program to C:\\temp\\swan-win\\10acd3a\\build-omp\\bin\\
swan.exe, the layout that build_suite.cmd and speed_suite.ps1 already use.
The last line on standard output is the Windows path of swan.exe, so a
script can take it with $(...); everything else goes to standard error.

Kinds: omp (OpenMP, the default), serial and mpi (MS-MPI). All are Release
builds without the tests, with the default options of the commit (LTO
included). --flags sets CMAKE_Fortran_FLAGS and --cmake-arg adds any other
CMake argument; a build with either needs a --variant name, so that it gets
a build directory of its own (build-<kind>-<variant>) and does not mix with
the default build.

The source of a commit is exported once and then reused; a second call
builds incrementally. --worktree builds the tracked files as they are now in
the working tree (through git stash create, which changes nothing in the
repository); files that git does not track yet are not included, so add
them first. Its source is exported again at every call.

Each build directory gets build-info.txt with the commit, the compiler
version and the CMake arguments, so that a time measured with the program
can name what it measured. The logs of CMake and Ninja are next to it.
"""

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

MSYS = r"C:\msys64"
GFORTRAN = MSYS + r"\ucrt64\bin\gfortran.exe"
KINDS = {
    "omp": ["-DOPENMP=ON"],
    "serial": ["-DOPENMP=OFF"],
    "mpi": ["-DMPI=ON"],
}
MARKER = "commit.txt"


def log(*args):
    print(*args, file=sys.stderr, flush=True)


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, text=True, capture_output=True, **kw).stdout.strip()


def win_path(path):
    return run(["wslpath", "-w", str(path)])


def wsl_path(path):
    return Path(run(["wslpath", "-u", path]))


def resolve(repo, args):
    """Return (full hash, name, whether the hash is a stash of the working tree)."""
    if args.worktree:
        head = run(["git", "rev-parse", "HEAD"], cwd=repo)
        stash = run(["git", "stash", "create"], cwd=repo)
        untracked = run(["git", "ls-files", "--others", "--exclude-standard", "--", "src", "CMakeLists.txt"],
                        cwd=repo)
        if untracked:
            log("warning: these files are not tracked and are left out:\n  " + untracked.replace("\n", "\n  "))
        name = args.name or "worktree-" + head[:7]
        if not stash:
            log("the working tree has no changes; building HEAD")
            return head, name, False
        return stash, name, True
    full = run(["git", "rev-parse", "--verify", args.commit + "^{commit}"], cwd=repo)
    return full, args.name or full[:7], False


def export(repo, full, dest, fresh):
    """Put the source of commit `full` in dest/src, once (or again if fresh)."""
    src = dest / "src"
    marker = dest / MARKER
    if src.exists():
        old = marker.read_text().strip() if marker.exists() else ""
        if not old:
            sys.exit(f"{src} exists but was not made by this script; choose another --name or --root")
        if old == full and not fresh:
            log(f"source of {full[:10]} already in {win_path(src)}")
            return
        if old != full and not fresh:
            sys.exit(f"{win_path(dest)} holds commit {old[:10]}, not {full[:10]}; choose another --name")
        shutil.rmtree(src)
    src.mkdir(parents=True)
    log(f"exporting {full[:10]} to {win_path(src)}")
    archive = subprocess.Popen(["git", "archive", full], cwd=repo, stdout=subprocess.PIPE)
    subprocess.run(["tar", "-x", "-C", str(src)], stdin=archive.stdout, check=True)
    if archive.wait() != 0:
        sys.exit("git archive failed")
    marker.write_text(full + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__.split("\n\n", 1)[1])
    p.add_argument("commit", nargs="?", default="HEAD", help="commit, branch or tag (default HEAD)")
    p.add_argument("--worktree", action="store_true", help="build the tracked files of the working tree")
    p.add_argument("--kind", choices=sorted(KINDS), default="omp", help="omp (default), serial or mpi")
    p.add_argument("--variant", help="name of a build with --flags or --cmake-arg")
    p.add_argument("--flags", help="CMAKE_Fortran_FLAGS, e.g. --flags='-g -fno-omit-frame-pointer'")
    p.add_argument("--cmake-arg", action="append", default=[], metavar="ARG",
                   help="extra CMake argument, may be repeated")
    p.add_argument("--root", default=r"C:\temp\swan-win", help=r"Windows folder for all builds (C:\temp\swan-win)")
    p.add_argument("--name", help="folder name under the root (default: short hash)")
    p.add_argument("--jobs", type=int, default=6, help="parallel compile jobs (6)")
    p.add_argument("--clean", action="store_true", help="remove the build directory first")
    args = p.parse_args()

    if (args.flags or args.cmake_arg) and not args.variant:
        p.error("--flags and --cmake-arg need --variant, so that the build gets its own directory")
    if not Path("/mnt/c").is_dir() or not shutil.which("cmd.exe"):
        sys.exit("this script runs under WSL and needs the Windows disk at /mnt/c and cmd.exe")
    if not wsl_path(GFORTRAN).exists():
        sys.exit(f"MSYS2 gfortran not found at {GFORTRAN}")

    repo = Path(run(["git", "rev-parse", "--show-toplevel"], cwd=Path(__file__).parent))
    full, name, is_stash = resolve(repo, args)
    dest = wsl_path(args.root) / name
    export(repo, full, dest, fresh=args.worktree)

    label = args.kind + (f"-{args.variant}" if args.variant else "")
    build = dest / f"build-{label}"
    if args.clean and build.exists():
        shutil.rmtree(build)
    cmake_args = ["-G", "Ninja", "-DCMAKE_Fortran_COMPILER=" + GFORTRAN.replace("\\", "/"),
                  "-DCMAKE_BUILD_TYPE=Release", "-DBUILD_TESTING=OFF"] + KINDS[args.kind]
    if args.flags:
        cmake_args.append("-DCMAKE_Fortran_FLAGS=" + args.flags)
    cmake_args += args.cmake_arg

    def q(arg):
        return f'"{arg}"' if any(c in arg for c in ' &|<>^') else arg

    w_src, w_build, w_dest = win_path(dest / "src"), win_path(build), win_path(dest)
    script = dest / f"build-{label}.cmd"
    script.write_text("\r\n".join([
        "@echo off",
        "setlocal",
        rf"set PATH={MSYS}\ucrt64\bin;%PATH%;{MSYS}\usr\bin",
        rf"gfortran --version > {w_build}\compiler.txt 2>&1",
        f"cmake -S {w_src} -B {w_build} " + " ".join(q(a) for a in cmake_args)
        + rf" > {w_dest}\cfg-{label}.log 2>&1 || exit /b 1",
        f"cmake --build {w_build} -j {args.jobs} --target swan.exe"
        + rf" > {w_dest}\build-{label}.log 2>&1 || exit /b 2",
        "",
    ]))
    build.mkdir(parents=True, exist_ok=True)

    log(f"building {label} of {full[:10]} in {w_build} (log: {w_dest}\\build-{label}.log)")
    # cmd.exe refuses a WSL folder as its working directory, so start it on C:
    rc = subprocess.run(["cmd.exe", "/c", win_path(script)], cwd="/mnt/c",
                        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
    exe = build / "bin" / "swan.exe"
    if rc != 0 or not exe.exists():
        which = f"cfg-{label}.log" if rc == 1 else f"build-{label}.log"
        logfile = dest / which
        tail = logfile.read_text(errors="replace").splitlines()[-25:] if logfile.exists() else []
        log("\n".join(tail))
        sys.exit(f"build failed (step {rc}); see {win_path(logfile)}")

    compiler = (build / "compiler.txt").read_text(errors="replace").splitlines()[0].strip()
    describe = subprocess.run(["git", "log", "-1", "--format=%h %s", full], cwd=repo,
                              text=True, capture_output=True).stdout.strip()
    (build / "build-info.txt").write_text("\n".join([
        f"commit: {full}" + (" (working tree, git stash create)" if is_stash else ""),
        f"subject: {describe}",
        f"kind: {label}",
        f"compiler: {compiler}",
        "cmake: " + " ".join(cmake_args),
        "",
    ]))
    log(f"done: {describe} | {label} | {compiler}")
    print(win_path(exe))


if __name__ == "__main__":
    main()
