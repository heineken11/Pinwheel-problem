"""Run all required checks from a fresh build. Python 3.10+ and GCC or Clang."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def run(*args):
    print("+", *map(str, args), flush=True)
    subprocess.run(args, cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true",
                        help="also run the independent cyclic deficit and binary partition checker")
    args = parser.parse_args()
    compiler = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise SystemExit("Install g++ or clang++ with 128-bit integer support, or set CXX.")
    for row in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = row.split(maxsplit=1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"File checksum differs for {name}.")
    print("All certificate hashes match.", flush=True)
    with tempfile.TemporaryDirectory() as path:
        binary = Path(path) / ("rates.exe" if os.name == "nt" else "rates")
        run(compiler, "-O3", "-std=c++17", "check_rates.cpp", "-o", binary)
        for name in ("n6", "n7", "n8", "n9", "small", "large", "marker", "middle"):
            run(binary, name, f"covers/{name}.txt")
        if args.audit:
            audit = Path(path) / ("audit.exe" if os.name == "nt" else "audit")
            run(compiler, "-O3", "-std=c++17", "audit.cpp", "-o", audit)
            run(audit, "covers")
    run(sys.executable, "check_obstruction.py")
    run(sys.executable, "-m", "unittest", "-v")
    print("PASS  All requested checks completed.", flush=True)


if __name__ == "__main__":
    main()
