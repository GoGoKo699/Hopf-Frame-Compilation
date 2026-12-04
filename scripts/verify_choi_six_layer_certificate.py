#!/usr/bin/env python3
"""Replay the exact four-bit certificate supporting the six-layer lower bound.

Requires Python 3.10+ and a GCC- or Clang-compatible C++17 compiler. The
nine imported certificate members are checked against their provenance
manifest and replayed from a temporary copy. No optimizer, network access,
or third-party Python package is needed. The analytic proof is separate.
"""
from __future__ import annotations

from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter


EVIDENCE = Path(__file__).resolve().parent / "certificates" / "choi_six_layer"
ORIGINAL_ZIP_SHA256 = "32cb706f76b756c43ae1ac4f03b02ef6fe7b1a413fe91c51077903327347bd15"
CERTIFICATE_FILES = frozenset({
    "verify_main.py",
    "local_envelope.cpp",
    "local_envelope.txt",
    "verify_envelope_independent.cpp",
    "verify_local_envelope.py",
    "verify_four_phase_envelope.py",
    "verify_four_phase_independent.py",
    "verify_grid_tolerance.py",
    "local_envelope_witness.tsv",
})


def load_certificate(directory: Path = EVIDENCE) -> dict[str, bytes]:
    """Read and authenticate a complete snapshot before executing any member."""
    directory = Path(directory)
    manifest = json.loads((directory / "PROVENANCE.json").read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or manifest.get("schema_version") != 1:
        raise ValueError("Unsupported Choi certificate provenance schema")
    if manifest.get("original_embedded_zip_sha256") != ORIGINAL_ZIP_SHA256:
        raise ValueError("Original embedded certificate digest does not match")
    hashes = manifest.get("local_sources_sha256")
    if not isinstance(hashes, dict) or set(hashes) != CERTIFICATE_FILES:
        raise ValueError("Provenance must cover exactly the nine certificate members")
    sources = {}
    for name in sorted(CERTIFICATE_FILES):
        source = directory / name
        if not source.is_file():
            raise ValueError(f"Missing certificate member: {name}")
        content = source.read_bytes()
        if sha256(content).hexdigest() != hashes[name]:
            raise ValueError(f"Certificate checksum mismatch: {name}")
        sources[name] = content
    return sources


def replay_environment() -> dict[str, str]:
    """Keep witness assertions active and resolve CXX before changing directory."""
    environment = dict(os.environ)
    environment.pop("PYTHONOPTIMIZE", None)
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    environment["LC_ALL"] = "C"
    compiler = shlex.split(environment.get("CXX", "c++"))
    if not compiler:
        raise ValueError("CXX must name a C++17 compiler")
    executable = shutil.which(compiler[0])
    if executable is None:
        raise RuntimeError(f"Required C++17 compiler not found: {compiler[0]}")
    compiler[0] = str(Path(executable).absolute())
    environment["CXX"] = shlex.join(compiler)
    return environment


def verify_certificate(directory: Path = EVIDENCE) -> float:
    """Run both enumerators, both phase replays, and exact grid transfer."""
    sources = load_certificate(directory)
    environment = replay_environment()
    started = perf_counter()
    with TemporaryDirectory(prefix="hopf-choi-certificate-") as temporary:
        replay = Path(temporary)
        for name, content in sources.items():
            (replay / name).write_bytes(content)
        # The original driver creates a second temporary directory for its
        # executables and independently reconstructs the archived finite data.
        process = subprocess.run(
            [sys.executable, "-B", str(replay / "verify_main.py")],
            cwd=replay, env=environment, capture_output=True, text=True,
        )
        if process.stdout:
            print(process.stdout, end="", flush=True)
        if process.returncode:
            raise RuntimeError(
                f"Exact Choi certificate replay failed ({process.returncode}):\n"
                f"{process.stderr}"
            )
        if process.stderr:
            print(process.stderr, end="", file=sys.stderr)
    if load_certificate(directory) != sources:
        raise RuntimeError("Tracked certificate members changed during replay")
    return perf_counter() - started


def main() -> int:
    if sys.version_info < (3, 10):
        print("FAIL Choi certificate: Python 3.10 or newer is required", file=sys.stderr)
        return 1
    try:
        elapsed = verify_certificate()
    except (OSError, ValueError, RuntimeError) as error:
        print(f"FAIL Choi certificate: {error}", file=sys.stderr)
        return 1
    print(
        "PASS Choi six-layer certificate: 417199 support spaces, 14848 "
        "rational witnesses, and exact 1024-angle-grid inequalities "
        f"({elapsed:.3f}s); tracked evidence preserved."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
