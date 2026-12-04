"""Fail closed before executing incomplete or changed exact evidence."""
from __future__ import annotations

import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts.verify_choi_six_layer_certificate import (
    EVIDENCE,
    load_certificate,
    replay_environment,
)


class ChoiSixLayerCertificateInputTests(unittest.TestCase):
    def test_changed_witness_is_rejected_before_execution(self) -> None:
        with TemporaryDirectory() as temporary:
            evidence = Path(temporary) / "evidence"
            shutil.copytree(EVIDENCE, evidence)
            witness = evidence / "local_envelope_witness.tsv"
            witness.write_bytes(witness.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "checksum mismatch.*witness"):
                load_certificate(evidence)

    def test_missing_independent_replay_is_rejected(self) -> None:
        with TemporaryDirectory() as temporary:
            evidence = Path(temporary) / "evidence"
            shutil.copytree(EVIDENCE, evidence)
            (evidence / "verify_four_phase_independent.py").unlink()
            with self.assertRaisesRegex(ValueError, "Missing certificate member"):
                load_certificate(evidence)

    def test_missing_compiler_is_an_error(self) -> None:
        with patch.dict(os.environ, {"CXX": "hopf-deliberately-missing-cxx"}):
            with self.assertRaisesRegex(RuntimeError, "compiler not found"):
                replay_environment()

    def test_optimization_cannot_disable_witness_assertions(self) -> None:
        with patch.dict(os.environ, {"PYTHONOPTIMIZE": "2", "CXX": "c++"}):
            with patch("scripts.verify_choi_six_layer_certificate.shutil.which",
                       return_value="/usr/bin/c++"):
                environment = replay_environment()
        self.assertNotIn("PYTHONOPTIMIZE", environment)
        self.assertEqual(environment["PYTHONDONTWRITEBYTECODE"], "1")


if __name__ == "__main__":
    unittest.main()
