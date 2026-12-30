"""Replay the proof, with optional regeneration and negative tests."""

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
DATA = ROOT / "data"


def run(*args):
    print("\n---", Path(args[1] if args[0] == sys.executable else args[0]).name, "---", flush=True)
    subprocess.run(args, check=True)


def check_manifest():
    for line in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        expected, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Digest mismatch: {name}")
    print("All distributed files match SHA256SUMS.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="also regenerate and test the input")
    parser.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--hashes", action="store_true", help="also check file integrity")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if not __debug__:
        raise RuntimeError("Run Python without -O or -OO.")
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    if args.hashes:
        check_manifest()
    run(sys.executable, SRC / "verify.py", DATA, str(args.jobs))
    if args.all:
        cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
        if not cxx:
            raise RuntimeError("The optional --all mode requires a C++17 compiler.")
        with tempfile.TemporaryDirectory(prefix="m5-") as tmp:
            out = Path(tmp)
            exe = out / ("cover.exe" if os.name == "nt" else "cover")
            run(sys.executable, SRC / "build.py", DATA, out)
            run(cxx, "-O2", "-ffp-contract=off", "-std=c++17", "-o", exe, SRC / "cover.cpp", "-lm")
            run(exe, out / "intervals.txt", out / "trace.txt")
            for name in ("example.json", "trace.txt"):
                identical = (out / name).read_bytes() == (DATA / name).read_bytes()
                print(f"{name} reproduced byte for byte: {identical}", flush=True)
            # Even a new valid partition must pass the full Arb verifier.
            run(sys.executable, SRC / "verify.py", out, str(args.jobs))
            run(sys.executable, SRC / "negative.py", DATA, out, exe, str(args.jobs))
    print("\nAll requested checks passed.")


if __name__ == "__main__":
    main()
