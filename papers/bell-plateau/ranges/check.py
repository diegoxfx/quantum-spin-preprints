"""Verify both extensions of the local plateau in a temporary directory."""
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
    parser.add_argument("--cxx", default=os.environ.get("CXX", "clang++"),
                        help="Clang-compatible compiler with signed _BitInt(2048)")
    parser.add_argument("--zig", action="store_true",
                        help="use zig c++ with --cxx pointing to the Zig executable")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise SystemExit("Run Python without optimization. All assertions must be enabled.")
    if sys.byteorder != "little":
        raise SystemExit("These verifiers require a little-endian target.")
    compiler = shutil.which(args.cxx)
    if not compiler:
        raise SystemExit("Compiler not found. Use --cxx clang++ or --zig --cxx zig.")
    with tempfile.TemporaryDirectory(prefix="plateau-ranges-") as folder:
        temp = Path(folder)

        def run(*args):
            print("\n==", Path(args[0]).name, *args[1:], "==", flush=True)
            subprocess.run(args, cwd=temp, check=True)

        def compile_cpp(name):
            exe = temp / (name + (".exe" if os.name == "nt" else ""))
            command = [compiler]
            if args.zig:
                command.append("c++")
            run(*command, "-O3", "-std=c++17", "-ffp-contract=off",
                ROOT / (name + ".cpp"), "-o", exe)
            return exe

        def stage(name):
            run(sys.executable, "-B", ROOT / (name + ".py"))

        stage("weights")
        compile_cpp("controls")
        stage("certify")
        for name in ("center", "identities", "exterior", "interval"):
            stage(name)
        run(compile_cpp("verify"))
    print("PASS: both extensions verified.")


if __name__ == "__main__":
    main()
