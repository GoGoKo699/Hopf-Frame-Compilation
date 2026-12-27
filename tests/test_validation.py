"""Regression checks for scope, failure reporting and the exact test helpers."""
import contextlib
import io
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import validate
from tests.exact_matrices import CI, CO, CQ2, Q2, cached_exact_arithmetic


class ValidationTests(unittest.TestCase):
    def test_short_runs_are_explicit(self):
        args = validate.parse_args([])
        self.assertFalse(args.quick or args.target or args.pr_base)
        with contextlib.redirect_stderr(io.StringIO()):
            for argv in (["--jobs", "0"], ["--quick", "--target", "tests.test_frames"]):
                with self.assertRaises(SystemExit):
                    validate.parse_args(argv)
        for names in ([], ["tests.test_nonexistent"], ["tests.test_frames", "tests"]):
            with self.assertRaises(ValueError):
                validate.select(names)
        ids = list(validate.test_ids(unittest.TestSuite(validate.select(validate.QUICK))))
        self.assertEqual(len(ids), len(set(ids)))
        self.assertIn("tests.test_frames", {name.rsplit(".", 2)[0] for name in ids})

    def test_only_existing_regular_documents_are_eligible(self):
        header = b":100644 100644 abc def M\0"
        docs = header + b"docs/a b.md\0" + header + b"llms.txt\0"
        self.assertTrue(validate.only_documents(docs))
        for path in (b"tests/a.py", b"requirements.txt", b"docs/llms.txt", b"data.json",
                     b"assets/example.svg", b"verification/local_envelope.txt"):
            self.assertFalse(validate.only_documents(docs + header + path + b"\0"))
        for diff in (b"", docs[:-1], docs.replace(b" M", b" D"),
                     docs.replace(b"100644", b"120000"), docs.replace(b" M", b" A")):
            self.assertFalse(validate.only_documents(diff))

    def test_uncertain_checkout_uses_full_suite(self):
        diff = b":100644 100644 abc def M\0README.md\0"
        with patch("validate.subprocess.check_output", side_effect=[b"base\n", b"head\n", diff]):
            self.assertTrue(validate.document_pr("base"))
        with patch("validate.subprocess.check_output", return_value=b"other\n"):
            self.assertFalse(validate.document_pr("base"))
        with patch("validate.subprocess.check_output", side_effect=OSError):
            self.assertFalse(validate.document_pr("base"))

    def test_parallel_worker_failures_are_visible_even_when_quiet(self):
        # Isolate a deliberately failing suite from the repository discovery.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copyfile(validate.__file__, root / "validate.py")
            tests = root / "tests"
            tests.mkdir()
            (tests / "__init__.py").touch()
            for i in range(2):
                (tests / f"test_{i}.py").write_text(
                    "import unittest\nclass Sample(unittest.TestCase):\n"
                    f"    def test_case(self): self.assertEqual({i}, 0, 'control failure')\n"
                )
            result = subprocess.run(
                [sys.executable, "validate.py", "--jobs", "2", "--quiet"],
                cwd=root, capture_output=True, text=True, timeout=60,
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn("control failure", result.stdout)
            self.assertIn("Ran 2 tests", result.stdout)

    def test_scalar_cache_preserves_values_and_restores_operators(self):
        original = CQ2.__add__, CQ2.__mul__
        inputs = [CO, CI, Q2(1, 2), -1, [2, 1]]
        expected = [(CI + x, CI * x) for x in inputs]
        with self.assertRaisesRegex(RuntimeError, "unwind"):
            with cached_exact_arithmetic():
                for _ in range(2):
                    self.assertEqual([(CI + x, CI * x) for x in inputs], expected)
                raise RuntimeError("unwind")
        self.assertEqual(original, (CQ2.__add__, CQ2.__mul__))
