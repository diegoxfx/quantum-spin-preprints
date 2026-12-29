"""Run the checks shipped with the preprints. No network access unless requested."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
PAPERS = ROOT / "papers"
SEED = ROOT / "supplements" / "werner-certificate"


def manifest():
    lines = (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest, path = line.split("  ", 1)
        if sha256((ROOT / path).read_bytes()).hexdigest() != digest:
            raise RuntimeError("SHA-256 mismatch for " + path)
    print("PASS SHA-256", len(lines), "files", flush=True)


def run(args, cwd, env):
    subprocess.run(args, cwd=cwd, check=True, env=env)


def grid_check(exe, source, small, cwd, env):
    """Check the orbit counts and exact numerators in the finite search."""
    def check(args, expected):
        print("Running", source, *args, flush=True)
        out = subprocess.run([str(exe), *map(str, args)], cwd=cwd, env=env,
                             check=True, capture_output=True, text=True)
        print(out.stdout, end="", flush=True)
        for item in expected:
            if item not in out.stdout:
                raise RuntimeError(f"{source} {args} did not report {item!r}")

    if source == "orbits.cpp":
        counts = [(6, 11, 19, 39), (62, 554, 6655, 124278), (243, 7752, 341595, 24991884)]
        for m, row in enumerate(counts, 1):
            check([m], [f"Open sites {n}, upper orbit count {count}\n"
                        for n, count in enumerate(row, 1)])
        return

    for m, num, den, states, actions in (
            (1, 8, 32, 75, 1736),
            (2, 128, 512, 131549, 6512434),
            (3, 648, 2592, 25341474, 7902854102)):
        if m == 3 and small:
            print("Skipping the full M=3 search (--grid-small)", flush=True)
            continue
        check([m, 1, 2], [f"Total {states} states, {actions} actions,",
                          f"Payoff ({num} + 0 sqrt2 + 0 sqrt3 + 0 sqrt6)/{den} ="])
    check([2, 0, 2], ["Payoff (2352 + 0 sqrt2 + 0 sqrt3 + 0 sqrt6)/8192 ="])


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--hashes", action="store_true", help="verify the release manifest")
    arg.add_argument("--python", action="store_true", help="run the standalone Python checks for selected papers")
    arg.add_argument("--cpp", action="store_true", help="run C++17 checks, including the mixed Python/C++ certificate")
    arg.add_argument("--all", action="store_true", help="hashes, Python and C++ (offline)")
    arg.add_argument("--paper", action="append", choices=sorted(p.name for p in PAPERS.iterdir() if p.is_dir()),
                     help="limit Python and C++ checks to this paper (repeatable)")
    arg.add_argument("--jobs", type=int, default=4, help="workers for the complex triangular check")
    arg.add_argument("--grid-small", action="store_true",
                     help="skip only the large M=3 dynamic program in bell-grid")
    seed = arg.add_mutually_exclusive_group()
    seed.add_argument("--werner-data", type=Path, help="also check a local d3.json from arXiv:2611.34921v2")
    seed.add_argument("--werner-download", action="store_true", help="fetch d3.json from arXiv and check it")
    a = arg.parse_args()
    if not (a.all or a.hashes or a.python or a.cpp or a.werner_data or a.werner_download):
        arg.error("choose at least one check")
    if a.jobs < 1:
        arg.error("--jobs must be positive")
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise RuntimeError("Assertions are required. Run without -O or -OO.")
    if a.all or a.hashes:
        manifest()
    env = dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    py = [sys.executable, "-s", "-B"]
    counts = {".py": 0, ".cpp": 0}
    # These certificates have shared imports, data files or compiled kernels.
    # Invoke each driver once, in its own source directory.
    plateau = PAPERS / "bell-plateau"
    graphs = PAPERS / "unitary-graphs"
    ordered = [plateau / file for file in (
        "loc/robust.py", "sep/upper.py", "sep/continuous.py", "sep/table.py",
        "threshold/strict.py", "threshold/fixed.py", "threshold/unrestricted.py",
        "loc/verify.cpp")]
    bundles = {
        plateau / "ranges": "check.py",
        PAPERS / "bell-neighbors": "check.py",
        PAPERS / "bell-onsets" / "certificates": "verify.py",
        PAPERS / "bell-ranks" / "crossing": "check.py",
    }
    paths = [p for p in PAPERS.rglob("*")
             if plateau not in p.parents and not any(d in p.parents for d in bundles)]
    for directory, name in bundles.items():
        if a.paper and directory.relative_to(PAPERS).parts[0] not in a.paper:
            continue
        kernels = len(list(directory.rglob("*.cpp")))
        if not (a.all or (a.cpp if kernels else a.python)):
            continue
        cc = []
        if kernels:
            cc = (["--zig", "--cxx", env["ZIG"]] if env.get("ZIG")
                  else ["--cxx", env.get("CXX", "clang++")])
        print("Checking", (directory / name).relative_to(ROOT), flush=True)
        run(py + [name] + cc, directory, env)
        counts[".py"] += 1
        counts[".cpp"] += kernels

    for path in sorted(paths) + ordered:
        if a.paper and path.relative_to(PAPERS).parts[0] not in a.paper:
            continue
        if path == graphs / "check_boxes.py":
            continue  # Invoked below with the temporary executable.
        if path == plateau / "loc" / "verify.cpp":
            if a.cpp or a.all:
                print("Checking", path.relative_to(ROOT), flush=True)
                cc = (["--zig", "--cxx", env["ZIG"]] if env.get("ZIG")
                      else ["--cxx", env.get("CXX", "c++")])
                run(py + ["loc/check.py"] + cc, plateau, env)
                counts[".cpp"] += 1
                counts[".py"] += 1
            continue
        grid = path.parent == PAPERS / "bell-grid"
        paired = path.parent == PAPERS / "antisymmetric-pair"
        if paired and path.name == "verify.py":
            continue  # This driver is executed together with its compiled kernel below.
        if path.suffix == ".py" and (a.python or a.all):
            print("Checking", path.relative_to(ROOT), flush=True)
            args = ["triangles.txt"] if paired and path.name == "check_long.py" else []
            run(py + [str(path)] + args, path.parent, env)
        elif path.suffix == ".cpp" and (a.cpp or a.all):
            print("Checking", path.relative_to(ROOT), flush=True)
            with TemporaryDirectory() as tmp:
                exe = Path(tmp) / ("check.exe" if os.name == "nt" else "check")
                cc = ([env["ZIG"], "c++", "-nostdlib++"] if env.get("ZIG")
                      else [env.get("CXX", "c++")])
                if grid and env.get("ZIG"):
                    cc.remove("-nostdlib++")
                if paired:
                    exe = Path(tmp) / ("verify.dll" if os.name == "nt" else "verify.so")
                    cc += ["-shared"]
                    if os.name != "nt":
                        cc += ["-fPIC"]
                if path == graphs / "asym.cpp":
                    cc += ["-fno-math-errno"]
                run(cc + ["-std=c++17", "-O3", "-ffp-contract=off", "-fno-exceptions",
                          str(path), "-o", str(exe)], tmp, env)
                if grid:
                    grid_check(exe, path.name, a.grid_small, tmp, env)
                elif paired:
                    driver = Path(tmp) / "verify.py"
                    shutil.copyfile(path.with_name("verify.py"), driver)
                    run(py + [str(driver), str(path.with_name("a8.txt"))], tmp, env)
                    counts[".py"] += 1
                elif path == graphs / "asym.cpp":
                    run(py + ["check_boxes.py", str(exe), str(a.jobs)], graphs, env)
                    counts[".py"] += 1
                else:
                    run([str(exe)], tmp, env)
        else:
            continue
        counts[path.suffix] += 1
    if a.werner_data or a.werner_download:
        opts = ["--data", str(a.werner_data.resolve())] if a.werner_data else ["--download"]
        run(py + [str(SEED / "check.py")] + opts, SEED, env)
    print("Completed", counts[".py"], "Python and", counts[".cpp"], "C++ checks in papers/")


if __name__ == "__main__":
    main()
