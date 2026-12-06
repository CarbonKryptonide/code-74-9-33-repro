"""Build the single-threaded verifier in place. Run under WSL from this directory."""

import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source, binary = ROOT / "gate3_walsh.cpp", ROOT / "gate3_walsh"
    with tempfile.TemporaryDirectory(dir=ROOT, prefix="gate3_build_") as stage:
        cmd = ["g++", "-std=c++20", "-O3", "-march=native", "-Wall", "-Wextra",
               source.name, "-o", str(Path(stage) / binary.name)]
        started = perf_counter()
        subprocess.run(cmd, check=True, cwd=ROOT, env={**os.environ, "TMPDIR": stage})
        seconds = perf_counter() - started
        Path(cmd[-1]).replace(binary)
    data = {
        "compiler": subprocess.check_output(["g++", "--version"], text=True).splitlines()[0],
        "command": cmd[:-1] + [binary.name],
        "affinity": sorted(os.sched_getaffinity(0)), "compile_wall_seconds": seconds,
        "source_sha256": digest(source), "binary_sha256": digest(binary),
    }
    (ROOT / "gate3_build.json").write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data))


if __name__ == "__main__":
    main()
