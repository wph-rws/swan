"""NUMERIC FREEZE under a strict stopping criterion.

Runs examples/setup/setup2d.swn with a stopping criterion of 1E-5 for 150
iterations, with two builds and with FREEZE 0, and prints for each the
largest difference per column of the table against a run of 200 iterations
without FREEZE (columns: Xp, Yp, depth, Hsig, set-up, Tm01, direction).
Run it from the root of the repository:

  python3 doc/measurements/freeze_strict_check.py OLD_EXE NEW_EXE WORKDIR
"""
import os, re, shutil, subprocess, sys, pathlib
old, new, out = sys.argv[1], sys.argv[2], pathlib.Path(sys.argv[3])
root = pathlib.Path.cwd()
shutil.rmtree(out, ignore_errors=True)
def run(tag, exe, numeric):
    w = out / tag
    shutil.copytree(root / "examples/setup", w)
    deck = re.sub(r"(?m)^NUMERIC .*$", numeric, (w / "setup2d.swn").read_text())
    (w / "INPUT").write_text(deck)
    subprocess.run([exe], cwd=w, capture_output=True, env=dict(os.environ, OMP_NUM_THREADS="2"), check=True)
    prt = (w / "PRINT").read_text(errors="replace")
    frozen = sum(int(l.split()[2]) for l in prt.splitlines() if "NUMERIC FREEZE:" in l)
    rows = [[float(x) for x in l.split()] for l in (w / "setup2d.tbl").read_text().splitlines()
            if l.strip() and not l.strip().startswith("%")]
    return rows, frozen
ref, _ = run("ref", new, "NUMERIC STOPC 0.000001 0.000001 0.000001 101 STAT 200 FREEZE 0")
strict = "NUMERIC STOPC 0.00001 0.00001 0.00001 99.5 STAT 150"
print((out / "ref" / "setup2d.tbl").read_text().splitlines()[:8])
for tag, exe, extra in (("old", old, ""), ("new", new, ""), ("off", new, " FREEZE 0")):
    rows, frozen = run(tag, exe, strict + extra)
    d = [max(abs(a[i] - b[i]) for a, b in zip(rows, ref)) for i in range(len(ref[0]))]
    print(tag, "point visits left out", frozen, "max difference per column", ["%.6f" % x for x in d])
