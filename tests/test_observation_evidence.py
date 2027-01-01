# SPDX-License-Identifier: GPL-3.0-only
import contextlib
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np

from et_cosmology import observation_evidence

NATIVE = all(importlib.util.find_spec(m) is not None for m in
             ("et_cosmology_native", "et_instrument_rust_native"))


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        if not NATIVE:
            if os.environ.get("ET_COSMOLOGY_REQUIRE_NATIVE") == "1":
                self.fail("native ET and cosmology extensions required")
            self.skipTest("native extensions unavailable")

    def test_command_and_files(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root)/"evidence"
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(observation_evidence.main([str(out), "--seed", "3"]), 0)
            evidence = json.loads((out/"evidence.json").read_text())
            self.assertEqual(json.loads(stdout.getvalue()), evidence)
            self.assertEqual(evidence["qualification"], "numerical fixture")
            self.assertEqual({p.name for p in out.iterdir()},
                             set(evidence["files_sha256"]) | {"evidence.json"})
            for name, digest in evidence["files_sha256"].items():
                self.assertEqual(hashlib.sha256((out/name).read_bytes()).hexdigest(), digest)
            with np.load(out/"spectra.npz", allow_pickle=False) as x:
                # The physical response, not the overlap, maps strain power.
                np.testing.assert_allclose(
                    x["sgwb_csd"][:, 0, 0]/x["total_strain_psd"],
                    x["physical_response"][:, 0, 0], rtol=1e-12)
                np.testing.assert_allclose(x["normalized_overlap"][0, 0, 0], 1, rtol=1e-3)
                np.testing.assert_allclose(x["detector_response"][0, 0, 0], .15, rtol=1e-3)
            with np.load(out/"samples.npz", allow_pickle=False) as x:
                self.assertEqual({k: x[k].shape for k in x},
                                 {k: (512, 3) for k in observation_evidence.COMPONENTS})
            first = {p.name: p.read_bytes() for p in out.iterdir()}
            observation_evidence.write(Path(root)/"again", 3)
            self.assertEqual(first, {p.name: p.read_bytes()
                                     for p in (Path(root)/"again").iterdir()})
            with self.assertRaises(FileExistsError):
                observation_evidence.write(out, 3)

    def test_seeds(self):
        for seed in range(3):
            self.assertTrue(observation_evidence.build(seed)[1]["passed"], seed)
        for seed in (-1, 1.5, True, 2**53):
            with self.assertRaises(ValueError):
                observation_evidence.build(seed)

    def test_wrong_environment_phase_is_reported(self):
        real = observation_evidence.MixedObservation

        def conjugated(signal, frequencies, psd, modes, *identity):
            return real(signal, frequencies, psd, modes.conj(), *identity)

        with mock.patch.object(observation_evidence, "MixedObservation", conjugated):
            evidence = observation_evidence.build(1)[1]
        self.assertFalse(evidence["passed"])
        for name in ("environment_covariance_oracle_error",
                     "measured_environment_delay_max_standard_errors"):
            self.assertFalse(evidence["checks"][name]["passed"])
        self.assertTrue(evidence["checks"]["sgwb_covariance_oracle_error"]["passed"])


if __name__ == "__main__":
    unittest.main()
