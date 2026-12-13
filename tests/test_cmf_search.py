"""Tests for the three-stage search pipeline and the command line interface.

Run from the repository root::

    python -m unittest tests.test_cmf_search -v
"""

import contextlib
import io
import os
import sys
import time
import unittest

import numpy as np
import sympy

from ramanujan.cmf import (
    CMFResult,
    exact_ansatz_search,
    find_conservative_field,
    gauge_equivalence_search,
    get_known_field,
    multi_start_search,
    proportional_ratio,
    verify_conservative,
)
from ramanujan.cmf.residual import theta_from_matrix

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from scripts.cmf_search import main as cli_main  # noqa: E402


def seeded_initial_guess(noise_level=1e-8):
    """Known e field + deterministic noise (the seeded end-to-end recovery test)."""
    field = get_known_field("e")
    theta_x = theta_from_matrix(field["mx"], 1)
    theta_y = theta_from_matrix(field["my"], 1)
    rng = np.random.default_rng(12345)
    noise = rng.standard_normal(24) * noise_level
    return [(theta_x + noise[:12], theta_y + noise[12:])]


class TestMultiStart(unittest.TestCase):
    def test_deterministic_and_converged(self):
        first = multi_start_search(1, restarts=4, seed=17)
        second = multi_start_search(1, restarts=4, seed=17)
        self.assertEqual(len(first), 4)
        self.assertEqual(len(second), 4)
        for candidate_a, candidate_b in zip(first, second):
            self.assertAlmostEqual(
                candidate_a["residual_norm"], candidate_b["residual_norm"], places=12
            )
            np.testing.assert_allclose(candidate_a["theta_x"], candidate_b["theta_x"])
        residuals = [candidate["residual_norm"] for candidate in first]
        self.assertEqual(residuals, sorted(residuals))
        self.assertTrue(all(value < 1e-8 for value in residuals))

    def test_different_seeds_differ(self):
        first = multi_start_search(1, restarts=2, seed=1)
        second = multi_start_search(1, restarts=2, seed=2)
        self.assertFalse(np.allclose(first[0]["theta_x"], second[0]["theta_x"]))


class TestSeededEndToEnd(unittest.TestCase):
    """Known e field + deterministic noise -> pipeline -> exact verification."""

    def test_seeded_recovery(self):
        result, diagnostics = find_conservative_field(
            1,
            restarts=0,
            seed=0,
            tol=1e-6,
            initial=seeded_initial_guess(),
            structured_fallback=False,
            return_diagnostics=True,
        )
        self.assertIsNotNone(result, diagnostics.get("status"))
        self.assertIsInstance(result, CMFResult)
        self.assertTrue(result.verified)
        self.assertTrue(verify_conservative(result.mx, result.my))
        field = get_known_field("e")
        ratio_mx = proportional_ratio(result.mx, field["mx"])
        ratio_my = proportional_ratio(result.my, field["my"])
        self.assertIsNotNone(ratio_mx)
        self.assertIsNotNone(ratio_my)
        # the pipeline reports the rational-reconstruction completion route
        self.assertIn("numeric+rationalize(MX)", result.method)
        self.assertEqual(diagnostics["rationalization_attempts"][0]["status"], "success")
        # deterministic: a second run gives the identical field
        again = find_conservative_field(
            1,
            restarts=0,
            seed=0,
            tol=1e-6,
            initial=seeded_initial_guess(),
            structured_fallback=False,
        )
        self.assertIsNotNone(again)
        self.assertEqual(again.mx, result.mx)
        self.assertEqual(again.my, result.my)


class TestStandardPipelineHonestFailure(unittest.TestCase):
    def test_random_restarts_do_not_rationalize(self):
        # Generic numerical solutions of the (positive-dimensional) degree-1
        # solution variety are not rational, so the standard three-stage pipeline
        # honestly fails and the CLI exit code would be 1.
        result, diagnostics = find_conservative_field(
            1,
            restarts=5,
            seed=0,
            tol=1e-8,
            structured_fallback=False,
            return_diagnostics=True,
        )
        self.assertIsNone(result)
        self.assertGreaterEqual(diagnostics["numeric_stage"]["num_converged"], 1)
        attempts = diagnostics["rationalization_attempts"]
        self.assertEqual(len(attempts), 4)
        self.assertTrue(all(attempt["status"] != "success" for attempt in attempts))
        self.assertTrue(
            any("rational" in attempt["status"] for attempt in attempts),
            [attempt["status"] for attempt in attempts],
        )


class TestStructuredFallback(unittest.TestCase):
    def test_ansatz_finds_verified_field_and_e_certificate(self):
        result, diagnostics = exact_ansatz_search(
            1, max_coeff=1, return_diagnostics=True
        )
        self.assertIsNotNone(result, diagnostics.get("status"))
        self.assertTrue(verify_conservative(result.mx, result.my))
        self.assertEqual(diagnostics["verified_candidates"], 1)
        self.assertLess(diagnostics["runtime_seconds"], 60.0)
        # The recovered field is exactly gauge-equivalent to the published e field.
        certificate = gauge_equivalence_search(
            result.mx, result.my, get_known_field("e")["mx"], get_known_field("e")["my"]
        )
        self.assertTrue(certificate["found"], certificate.get("reason"))

    def test_ansatz_candidate_limit(self):
        result, diagnostics = exact_ansatz_search(
            1, max_coeff=1, max_candidates=10, return_diagnostics=True
        )
        self.assertIsNone(result)
        self.assertIn("too large", diagnostics["status"])

    def test_full_degree_one_search_uses_fallback(self):
        start = time.perf_counter()
        result, diagnostics = find_conservative_field(
            1, restarts=10, seed=0, tol=1e-8, return_diagnostics=True
        )
        runtime = time.perf_counter() - start
        self.assertIsNotNone(result, diagnostics.get("status"))
        self.assertTrue(verify_conservative(result.mx, result.my))
        self.assertIn("structured-ansatz", result.method)
        self.assertTrue(diagnostics["structured_fallback"]["status"] == "success")
        self.assertLess(runtime, 60.0)


class TestTimeout(unittest.TestCase):
    def test_expired_deadline(self):
        start = time.perf_counter()
        result = find_conservative_field(
            1,
            restarts=5,
            seed=0,
            deadline=time.monotonic() - 1.0,
            structured_fallback=False,
        )
        self.assertIsNone(result)
        self.assertLess(time.perf_counter() - start, 10.0)


class TestCommandLine(unittest.TestCase):
    def _run(self, argv):
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured):
            status = cli_main(argv)
        return status, captured.getvalue()

    def test_verify_known(self):
        status, output = self._run(["--verify-known"])
        self.assertEqual(status, 0)
        self.assertIn("All 4 published fields verified exactly", output)
        for name in ("e", "pi", "zeta(2)", "zeta(3)"):
            self.assertIn(name, output)
        self.assertIn("[VERIFIED]", output)

    def test_search_degree_one(self):
        status, output = self._run(
            ["--degree", "1", "--restarts", "5", "--seed", "0", "--timeout", "120"]
        )
        self.assertEqual(status, 0)
        self.assertIn("FOUND a conservative matrix field", output)
        self.assertIn("exact symbolic verification: PASSED", output)
        self.assertIn("gauge-equivalent to the published e field", output)

    def test_search_without_fallback_returns_failure(self):
        status, output = self._run(
            [
                "--degree",
                "1",
                "--restarts",
                "3",
                "--seed",
                "0",
                "--no-structured-fallback",
                "--timeout",
                "120",
            ]
        )
        self.assertEqual(status, 1)
        self.assertIn("NO verified conservative matrix field found", output)


if __name__ == "__main__":
    unittest.main()
