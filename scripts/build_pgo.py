#!/usr/bin/env python3
"""Build SWAN with profile-guided optimization (gfortran).

Three steps in one build directory: a build with SWAN_PGO=GENERATE, which
writes how often each branch and loop runs; training runs of a few example
decks with that program; and a build with SWAN_PGO=USE, which optimizes with
those counts. The profile data are tied to the object files, so both builds
use the same directory.

  python3 scripts/build_pgo.py --build build-pgo [--openmp] [--mpi]
          [--fc /usr/bin/gfortran-16] [--threads 4] [--deck DIR/FILE ...]

Without --deck it trains on Voordelta, the sphys test model (the so-rp
physics on a small grid), a nonstationary run and a deck with a current. The
program to use is BUILD/bin/swan.exe afterwards. Training adds a few minutes
to the build.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DECKS = [
    ROOT / "examples/voordelta/voordelta.swn",
    ROOT / "examples/testmodels/sphys/INPUT",
    ROOT / "examples/nonstationary/regular/nonstationary_regular.swn",
    ROOT / "benchmarks/windows/decks/current_strong/INPUT",
]


def run(cmd, **kw):
    print("+", " ".join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], check=True, **kw)


def configure_and_build(build, args, mode):
    opts = [f"-DSWAN_PGO={mode}", "-DCMAKE_BUILD_TYPE=Release", "-DBUILD_TESTING=OFF",
            f"-DCMAKE_Fortran_COMPILER={args.fc}", f"-DOPENMP={'ON' if args.openmp else 'OFF'}",
            f"-DMPI={'ON' if args.mpi else 'OFF'}"]
    gen = ["-G", "Ninja"] if shutil.which("ninja") and not (build / "CMakeCache.txt").exists() else []
    run(["cmake", "-S", ROOT, "-B", build, *gen, *opts])
    run(["cmake", "--build", build, "--target", "swan.exe", "-j", str(os.cpu_count() or 4)])


def train(exe, decks, threads):
    for deck in decks:
        with tempfile.TemporaryDirectory(prefix="swan-pgo-", dir=exe.parents[2]) as tmp:
            work = Path(tmp)
            for item in deck.parent.iterdir():
                if item.is_file():
                    shutil.copy2(item, work / item.name)
            if deck.name != "INPUT":
                shutil.copy2(deck, work / "INPUT")
            env = dict(os.environ, OMP_NUM_THREADS=str(threads))
            print(f"training on {deck.relative_to(ROOT)}", flush=True)
            subprocess.run([str(exe)], cwd=work, env=env, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL, check=False, timeout=3600)
            if not (work / "norm_end").exists():
                sys.exit(f"training run of {deck} did not end normally")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--build", type=Path, default=ROOT / "build-pgo")
    p.add_argument("--fc", default="/usr/bin/gfortran-16")
    p.add_argument("--openmp", action="store_true")
    p.add_argument("--mpi", action="store_true")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--deck", type=Path, nargs="*", default=DECKS)
    args = p.parse_args()
    build = args.build.resolve()
    data = build / "pgo-data"
    if data.exists():
        shutil.rmtree(data)
    configure_and_build(build, args, "GENERATE")
    train(build / "bin/swan.exe", [d.resolve() for d in args.deck], args.threads)
    configure_and_build(build, args, "USE")
    print(f"done: {build / 'bin/swan.exe'}")


if __name__ == "__main__":
    main()
