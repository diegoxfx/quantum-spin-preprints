"""Verify the rank-(4,3,3,2) bound and the saturation identities."""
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
                        help="path or name of the C++17 compiler with signed 128-bit integers")
    parser.add_argument("--zig", action="store_true",
                        help="use zig c++ with --cxx pointing to the Zig executable")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise SystemExit("Enable assertions and run Python without optimization.")
    compiler = shutil.which(args.cxx)
    if not compiler:
        raise SystemExit("Compiler not found. Use --cxx or --zig --cxx with the executable path.")
    with tempfile.TemporaryDirectory(prefix="crossing-proof-") as folder:
        temp = Path(folder)
        print("Checking the algebra and the central cube.", flush=True)
        subprocess.run([sys.executable, "-s", "-B", str(ROOT / "algebra.py")],
                       cwd=temp, check=True)
        exe = temp / ("boxes.exe" if os.name == "nt" else "boxes")
        cmd = [compiler]
        if args.zig:
            cmd.extend(["c++", "-nostdlib++"])
        cmd.extend(["-std=c++17", "-O2", "-ffp-contract=off", "-ftrapv",
                    "-fno-exceptions", "-fno-rtti", str(ROOT / "boxes.cpp"),
                    "-o", str(exe)])
        print("Compiling the affine arithmetic verifier.", flush=True)
        subprocess.run(cmd, cwd=temp, check=True)
        result = subprocess.run([str(exe)], cwd=temp, check=True,
                                stdout=subprocess.PIPE, text=True)
        print(result.stdout, end="")
        expected = ("OK nodes 78545 maxdepth 20 "
                    "(outside, centre, direct, two signs, menu) 440 4 341 63644 4298")
        if result.stdout.strip() != expected:
            raise SystemExit("Unexpected coverage counts.")
    print("All checks passed.")


if __name__ == "__main__":
    main()
