"""Run the uniform LOCC checks for the Bell crossing plateau."""
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cxx", default=os.environ.get("CXX", "c++"),
                        help="compiler executable (including a path if desired)")
    parser.add_argument("--zig", action="store_true",
                        help="use zig c++ with --cxx pointing to the Zig executable")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise SystemExit("Run Python without optimization. All assertions must be enabled.")
    if sys.byteorder != "little":
        raise SystemExit("The proof reader requires a little-endian target.")
    compiler = shutil.which(args.cxx)
    if not compiler:
        raise SystemExit("C++ compiler not found. See REPRODUCING.md for --cxx and --zig.")
    stages = ("ball_uniform.py", "exterior.py", "interval.py",
              "ball_id.py", "identities.py")
    with tempfile.TemporaryDirectory(prefix="angle-proof-") as folder:
        temp = Path(folder)
        for name in ("tree1.txt", "tree-1.txt"):
            shutil.copyfile(ROOT / name, temp / name)
        for stage in stages:
            print("\n==", stage, "==", flush=True)
            subprocess.run([sys.executable, "-B", str(ROOT / stage)], cwd=temp, check=True)
        print("\n== Compile the annulus verifier ==", flush=True)
        exe = temp / ("verify.exe" if os.name == "nt" else "verify")
        command = [compiler]
        if args.zig:
            command.extend(["c++", "-nostdlib++"])
        command.extend(["-std=c++17", "-O3", "-fno-exceptions", "-ffp-contract=off", str(ROOT / "verify.cpp"),
                        "-o", str(exe)])
        subprocess.run(command, cwd=temp, check=True)
        print("\n== Entire annulus ==", flush=True)
        result = subprocess.run([str(exe)], cwd=temp, check=True, stdout=subprocess.PIPE,
                                text=True)
        print(result.stdout, end="")
        expected = "OK sign -1, cumulative nodes 214886 checks 886048020 leaves 68846 pruned 38598 depth 43"
        if expected not in result.stdout:
            raise SystemExit("Unexpected certificate traversal counts.")
    print("PASS: all exact checks completed.")


if __name__ == "__main__":
    main()
