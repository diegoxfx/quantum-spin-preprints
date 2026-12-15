"""Check the d=3 data of I. Faisal, arXiv:2611.34921v2, with local code only."""
import argparse
import hashlib
import io
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

HERE = Path(__file__).resolve().parent
URL = "https://arxiv.org/src/2611.34921v2"
MEMBER = "code/certificates/d3.json"
SIZE = 10_691_479
SHA = "8c60991127edb41274b586aff86abcf233ee40e8865256ccb97f73535b5b7a36"
LIMIT = 64 * 1024**2


def download():
    with urllib.request.urlopen(URL, timeout=120) as stream:
        if not stream.geturl().startswith("https://"):
            raise ValueError("Expected HTTPS")
        data = stream.read(LIMIT + 1)
    if len(data) > LIMIT:
        raise ValueError("Unexpected source archive size")
    print("SHA-256 of source archive", hashlib.sha256(data).hexdigest(), flush=True)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r|*") as archive:
        for item in archive:
            if item.name in (MEMBER, "./" + MEMBER):
                if not item.isfile() or item.size != SIZE:
                    raise ValueError("Unexpected member type or size")
                return archive.extractfile(item).read(SIZE + 1)
    raise ValueError("Pinned certificate missing")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--data", type=Path, help="local copy of d3.json")
    choice.add_argument("--download", action="store_true", help="read v2 source from arXiv")
    args = parser.parse_args()
    if not __debug__ or sys.flags.optimize:
        raise RuntimeError("Run without -O or -OO")
    if args.download:
        raw = download()
    else:
        with args.data.open("rb") as stream:
            raw = stream.read(SIZE + 1)
    if len(raw) != SIZE or hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("Wrong d3.json length or SHA-256")
    print("Verified d3.json", SHA, flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "d3.json"
        path.write_bytes(raw)
        for script in ("output.py", "dense.py", "audit.py"):
            cmd = [sys.executable, "-B", "-s", str(HERE / script)]
            if script != "dense.py":
                cmd.append(str(path))
            subprocess.run(cmd, cwd=HERE, check=True)
    print("PASS d3 certificate for the specified Werner input")


if __name__ == "__main__":
    main()
