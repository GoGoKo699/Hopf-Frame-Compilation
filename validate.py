#!/usr/bin/env python3
"""Run all tests by default, or request quick or targeted feedback."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import io
import multiprocessing
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
import unittest

ROOT = Path(__file__).resolve().parent
# All document readers, then small scientific checks of the main contracts.
QUICK = (
    "tests.test_repository_navigation",
    "tests.test_reviewer_narrative",
    "tests.test_math_typography",
    "tests.test_hyphen_inline_math",
    "tests.test_presentation",
    "tests.test_literature_policy",
    "tests.test_provenance",
    "tests.test_frames",
    "tests.test_approximation_contract",
    "tests.test_joint_return_frames",
    "tests.test_zero_clean_frames",
    "tests.test_choi_six_layer_certificate",
    "tests.test_validation",
)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument("--quick", action="store_true", help="document checks and small fixtures")
    scope.add_argument("--target", nargs="+", metavar="NAME",
                       help="dotted unittest names, e.g. tests.test_frames")
    scope.add_argument("--pr-base", metavar="SHA",
                       help="CI only: quick for edits to existing documents on a verified PR base")
    parser.add_argument("--jobs", type=int, default=1, help="parallel processes (default 1)")
    parser.add_argument("--quiet", action="store_true", help="suppress passing test names")
    parser.add_argument("--list", action="store_true", help="print selected test IDs and exit")
    args = parser.parse_args(argv)
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    return args


def only_documents(diff: bytes) -> bool:
    """Read raw -z output without filename quoting, rename detection or path limits."""
    records = diff.split(b"\0")
    if records.pop() or not records or len(records) % 2:
        return False
    for meta, path in zip(records[::2], records[1::2]):
        if not (meta.startswith(b":100644 100644 ") and meta.endswith(b" M")):
            return False
        if path != b"llms.txt" and not path.endswith(b".md"):
            return False
    return True


def document_pr(base: str) -> bool:
    """Only shorten a verified merge checkout. Any uncertainty runs everything."""
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT, stderr=subprocess.PIPE)

    try:
        if git("rev-parse", "HEAD^1").strip() != base.encode():
            return False
        git("rev-parse", "--verify", "HEAD^2")
        diff = git("diff", "--raw", "-z", "--no-renames", "--ignore-submodules=none",
                   "HEAD^1", "HEAD", "--")
    except (OSError, subprocess.CalledProcessError):
        return False
    return only_documents(diff)


def select(names=None):
    """Keep discovery's module suites intact, including class and module fixtures."""
    loader = unittest.TestLoader()
    if names is None:
        suites = list(loader.discover(str(ROOT / "tests"), pattern="test_*.py",
                                      top_level_dir=str(ROOT)))
    else:
        suites = [loader.loadTestsFromName(name) for name in names]
    if loader.errors:
        raise ValueError("\n".join(loader.errors))
    if names is not None and any(not s.countTestCases() for s in suites):
        raise ValueError("An explicitly requested suite is empty")
    suites = [s for s in suites if s.countTestCases()]
    if not suites:
        raise ValueError("No tests selected")
    return suites


def test_ids(suite):
    for test in suite:
        if isinstance(test, unittest.TestSuite):
            yield from test_ids(test)
        else:
            yield test.id()


def run_group(suite, quiet):
    """Capture a whole module's output, so concurrent failure traces stay readable."""
    stream = io.StringIO()
    started = time.monotonic()
    result = unittest.TextTestRunner(stream=stream, verbosity=1 if quiet else 2).run(suite)
    return result.wasSuccessful(), result.testsRun, time.monotonic() - started, stream.getvalue()


def parallel(suites, jobs, quiet):
    # Separate processes isolate mutable fixtures. Submit the discovered suites
    # themselves, so a second, narrower glob cannot change the collection.
    ok, total, timings = True, 0, []
    started = time.monotonic()
    with ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("spawn")) as pool:
        pending = {pool.submit(run_group, suite, quiet): suite for suite in suites}
        for future in as_completed(pending):
            suite = pending[future]
            name = next(test_ids(suite)).rsplit(".", 2)[0]
            passed, count, elapsed, output = future.result()
            total += count
            timings.append((elapsed, name))
            if not quiet or not passed:
                print(output, end="", flush=True)
            if count != suite.countTestCases():
                print(f"{name} ran {count} of {suite.countTestCases()} tests", flush=True)
                passed = False
            ok &= passed
    print(f"Ran {total} tests in {time.monotonic() - started:.2f}s with {jobs} workers")
    print("Slowest groups")
    for elapsed, name in sorted(timings, reverse=True)[:5]:
        print(f"  {elapsed:7.2f}s  {name}")
    return ok


def main(argv=None):
    args = parse_args(argv)
    if not __debug__:
        sys.exit("Tests require assertions. Run Python without optimization.")
    # Small matrix checks lose time to thread pools, even in a single process.
    # Set defaults before loading NumPy. Spawned workers inherit them.
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(variable, "1")
    import numpy as np

    quick = args.quick or (args.pr_base and document_pr(args.pr_base))
    names = QUICK if quick else args.target
    try:
        suites = select(names)
    except (ImportError, ValueError, AttributeError) as exc:
        sys.exit(str(exc))
    suite = unittest.TestSuite(suites)
    if args.list:
        print(*test_ids(suite), sep="\n")
        return 0

    scope = "quick" if quick else "targeted" if args.target else "full"
    count = suite.countTestCases()
    print(f"Python: {platform.python_version()}")
    print(f"NumPy: {np.__version__}")
    print(f"Selected {count} tests ({scope})", flush=True)
    if args.jobs == 1 or len(suites) == 1:
        result = unittest.TextTestRunner(
            stream=sys.stdout, verbosity=1 if args.quiet else 2
        ).run(suite)
        return 0 if result.wasSuccessful() and result.testsRun == count else 1
    return 0 if parallel(suites, args.jobs, args.quiet) else 1


if __name__ == "__main__":
    raise SystemExit(main())
