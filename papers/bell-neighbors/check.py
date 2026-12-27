"""Reconstruct and verify all exact certificates for the neighboring supports."""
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
                        help="Clang executable supporting _BitInt, or Zig with --zig")
    parser.add_argument("--zig", action="store_true",
                        help="use zig c++ with --cxx pointing to the Zig executable")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise SystemExit("Run Python with assertions enabled.")
    compiler = shutil.which(args.cxx)
    if not compiler:
        raise SystemExit("Compiler not found. Use --cxx and optionally --zig.")
    with tempfile.TemporaryDirectory(prefix="neighbors-") as folder:
        work = Path(folder)
        for name in ("weights", "radius", "angles", "high", "quartic"):
            print("\n==", name, "==", flush=True)
            prefix = "" if name in ("weights", "radius") else "generate_"
            script = ROOT / (prefix + name + ".py")
            subprocess.run([sys.executable, "-B", str(script)], cwd=work, check=True)
            if not prefix:
                continue
            exe = work / (name + (".exe" if os.name == "nt" else ""))
            cmd = [compiler]
            if args.zig:
                cmd += ["c++", "-nostdlib++", "-nostdinc++"]
            cmd += ["-std=c++17", "-O3", "-fno-exceptions", "-fno-rtti",
                    str(ROOT / (name + ".cpp")), "-o", str(exe)]
            subprocess.run(cmd, cwd=work, check=True)
            subprocess.run([str(exe)], cwd=work, check=True)
    print("PASS - all exact certificates verified.")


if __name__ == "__main__":
    main()
