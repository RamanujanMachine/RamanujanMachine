"""Tests for the core conservative matrix field modules (no search pipeline).

Run from the repository root::

    python -m unittest tests.test_cmf_field -v
"""

import time
import unittest

import numpy as np
import sympy

from ramanujan.cmf import (
    KNOWN_FIELDS,
    PolyMatrix,
    bilinear_tensor,
    build_first_matrix_operator,
    build_linear_operator,
    canonical_primitive_matrix,
    complete_first_matrix,
    complete_second_matrix,
    conservative_residual,
    detect_pure_gauge,
    fix_gauges,
    gauge_equivalence_search,
    get_known_field,
    levenberg_marquardt,
    minimize_residual,
    monomials_upto,
    nondegeneracy_checks,
    polymatrices_from_theta,
    proportional_ratio,
    rationalize_matrix,
    rationalize_vector,
    residual_and_jacobian,
    verify_conservative,
    verify_known_fields,
)
from ramanujan.cmf.residual import theta_from_matrix

X, Y = sympy.symbols("x y")


def random_polymatrix(rng, degree, exact=False, max_coeff=3):
    nmon = len(monomials_upto(degree))
    if exact:
        coefficients = np.empty((2, 2, nmon), dtype=object)
        for index in np.ndindex(2, 2, nmon):
            coefficients[index] = sympy.Integer(int(rng.integers(-max_coeff, max_coeff + 1)))
    else:
        coefficients = rng.integers(-max_coeff, max_coeff + 1, size=(2, 2, nmon)).astype(float)
    return PolyMatrix(coefficients, degree=degree)


class TestMonomials(unittest.TestCase):
    def test_order_and_counts(self):
        self.assertEqual(monomials_upto(0), [(0, 0)])
        self.assertEqual(
            monomials_upto(2), [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
        )
        for degree in range(6):
            self.assertEqual(len(monomials_upto(degree)), (degree + 1) * (degree + 2) // 2)
            self.assertTrue(all(i + j <= degree for (i, j) in monomials_upto(degree)))

    def test_negative_degree_rejected(self):
        with self.assertRaises(ValueError):
            monomials_upto(-1)


class TestPolyMatrix(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(1234)
        self.x, self.y = X, Y

    def test_roundtrip_sympy(self):
        matrix = sympy.Matrix(
            [[0, X + 1], [1, -(X + Y + 1)]]
        )
        polynomial = PolyMatrix.from_sympy(matrix)
        self.assertEqual(polynomial.degree, 1)
        self.assertTrue(polynomial.is_exact)
        self.assertEqual(polynomial.to_sympy(), matrix)
        self.assertTrue(polynomial.equals(matrix))

    def test_from_polynomials_and_constant(self):
        nested = [[X**2 + Y, 0], [1 - Y, -X * Y]]
        polynomial = PolyMatrix.from_polynomials(nested)
        self.assertEqual(polynomial.degree, 2)
        self.assertEqual(polynomial.to_sympy(), sympy.Matrix(nested))
        constant = PolyMatrix.constant([[1, 2], [3, 4]])
        self.assertEqual(constant.degree, 0)
        np.testing.assert_allclose(
            np.array(constant.to_sympy()).astype(float), [[1, 2], [3, 4]]
        )
        self.assertTrue(PolyMatrix.zero(2).is_zero())

    def test_matmul_matches_sympy(self):
        for degree_a, degree_b in [(0, 1), (1, 1), (1, 2), (2, 2)]:
            mat_a = random_polymatrix(self.rng, degree_a)
            mat_b = random_polymatrix(self.rng, degree_b)
            product = mat_a.matmul(mat_b)
            expected = sympy.expand(mat_a.to_sympy() * mat_b.to_sympy())
            self.assertEqual(product.degree, degree_a + degree_b)
            self.assertEqual(product.to_sympy(), expected)
            # association order: (A*B)*C == A*(B*C)
            mat_c = random_polymatrix(self.rng, 1)
            lhs = mat_a.matmul(mat_b).matmul(mat_c)
            rhs = mat_a.matmul(mat_b.matmul(mat_c))
            self.assertEqual(lhs.to_sympy(), rhs.to_sympy())

    def test_exact_arithmetic_stays_exact(self):
        mat_a = PolyMatrix.from_sympy(sympy.Matrix([[sympy.Rational(1, 2), X], [0, Y]]))
        mat_b = PolyMatrix.from_sympy(sympy.Matrix([[X, 0], [sympy.Rational(-1, 3), 1]]))
        product = mat_a.matmul(mat_b)
        self.assertTrue(product.is_exact)
        expected = sympy.expand(mat_a.to_sympy() * mat_b.to_sympy())
        self.assertEqual(product.to_sympy(), expected)
        # explicit rational coefficient check
        self.assertEqual(product.to_sympy()[0, 0], X / 6)
        self.assertEqual(product.to_sympy()[1, 0], -Y / 3)

    def test_shift(self):
        polynomial = random_polymatrix(self.rng, 2)
        shifted = polynomial.shift(2, -3)
        expected = polynomial.to_sympy().subs({X: X + 2, Y: Y - 3}, simultaneous=True)
        self.assertEqual(shifted.to_sympy(), sympy.expand(expected))
        # shifting by zero is the identity
        self.assertEqual(polynomial.shift(0, 0).to_sympy(), polynomial.to_sympy())

    def test_exact_shift(self):
        polynomial = PolyMatrix.from_sympy(sympy.Matrix([[X**2 - Y, sympy.Rational(1, 2) * X * Y], [0, 1]]))
        shifted = polynomial.shift(sympy.Rational(1, 2), sympy.Rational(-1, 3))
        expected = sympy.expand(
            polynomial.to_sympy().subs(
                {X: X + sympy.Rational(1, 2), Y: Y - sympy.Rational(1, 3)},
                simultaneous=True,
            )
        )
        self.assertEqual(shifted.to_sympy(), expected)

    def test_evaluate(self):
        polynomial = random_polymatrix(self.rng, 2)
        value = polynomial.evaluate(0.5, -1.25)
        expected = polynomial.to_sympy().subs({X: 0.5, Y: -1.25})
        for i in range(2):
            for j in range(2):
                self.assertAlmostEqual(value[i, j], float(expected[i, j]), places=12)

    def test_add_sub_scalar(self):
        mat_a = random_polymatrix(self.rng, 1)
        mat_b = random_polymatrix(self.rng, 2)
        self.assertEqual(
            mat_a.add(mat_b).to_sympy(),
            sympy.expand(mat_a.to_sympy() + mat_b.to_sympy()),
        )
        self.assertEqual(
            mat_a.sub(mat_b).to_sympy(),
            sympy.expand(mat_a.to_sympy() - mat_b.to_sympy()),
        )
        self.assertEqual((mat_a * 3).to_sympy(), sympy.expand(3 * mat_a.to_sympy()))


class TestResidual(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(7)

    def test_tensor_matches_polymatrix_residual(self):
        for degree in (1, 2):
            nmon = len(monomials_upto(degree))
            n = 4 * nmon
            theta_x = self.rng.standard_normal(n)
            theta_y = self.rng.standard_normal(n)
            tensor_residual, _, _ = residual_and_jacobian(theta_x, theta_y, degree)
            mx, my = polymatrices_from_theta(theta_x, theta_y, degree)
            direct = conservative_residual(mx, my)
            self.assertEqual(tensor_residual.shape, direct.shape)
            np.testing.assert_allclose(tensor_residual, direct, atol=1e-10)

    def test_analytic_jacobian_vs_finite_differences(self):
        epsilon = 1e-6
        for degree in (1, 2):
            nmon = len(monomials_upto(degree))
            n = 4 * nmon
            theta_x = self.rng.standard_normal(n)
            theta_y = self.rng.standard_normal(n)
            _, jacobian_x, jacobian_y = residual_and_jacobian(theta_x, theta_y, degree)

            def residual_at(point_x, point_y):
                mx, my = polymatrices_from_theta(point_x, point_y, degree)
                return conservative_residual(mx, my)

            finite_x = np.zeros_like(jacobian_x)
            finite_y = np.zeros_like(jacobian_y)
            for index in range(n):
                plus = theta_x.copy()
                minus = theta_x.copy()
                plus[index] += epsilon
                minus[index] -= epsilon
                finite_x[:, index] = (residual_at(plus, theta_y) - residual_at(minus, theta_y)) / (2 * epsilon)
                plus = theta_y.copy()
                minus = theta_y.copy()
                plus[index] += epsilon
                minus[index] -= epsilon
                finite_y[:, index] = (residual_at(theta_x, plus) - residual_at(theta_x, minus)) / (2 * epsilon)
            # tolerance required by the specification is ~1e-6
            self.assertLess(np.max(np.abs(jacobian_x - finite_x)), 1e-6)
            self.assertLess(np.max(np.abs(jacobian_y - finite_y)), 1e-6)

    def test_linear_operators(self):
        for degree in (1, 2):
            nmon = len(monomials_upto(degree))
            n = 4 * nmon
            theta_x = self.rng.standard_normal(n)
            theta_y = self.rng.standard_normal(n)
            residual, _, _ = residual_and_jacobian(theta_x, theta_y, degree)
            operator_second = build_linear_operator(theta_x, degree)
            self.assertEqual(operator_second.shape, (residual.size, n))
            np.testing.assert_allclose(operator_second @ theta_y, residual, atol=1e-10)
            operator_first = build_first_matrix_operator(theta_y, degree)
            np.testing.assert_allclose(operator_first @ theta_x, residual, atol=1e-10)

    def test_published_fields_have_zero_residual(self):
        for field in KNOWN_FIELDS:
            mx = PolyMatrix.from_sympy(field["mx"], degree=field["degree"])
            my = PolyMatrix.from_sympy(field["my"], degree=field["degree"])
            residual = conservative_residual(mx, my)
            self.assertLess(float(np.linalg.norm(residual)), 1e-12, field["name"])

    def test_tensor_is_read_only(self):
        tensor = bilinear_tensor(1)
        self.assertFalse(tensor.flags.writeable)
        with self.assertRaises(ValueError):
            tensor[0, 0, 0] = 5


class TestOptimize(unittest.TestCase):
    def test_levenberg_marquardt_on_toy_problem(self):
        target = np.array([1.5, -2.0, 0.25])

        def residual(parameters):
            return np.array(
                [
                    parameters[0] ** 2 - target[0] ** 2,
                    np.sin(parameters[1]) - np.sin(target[1]),
                    parameters[2] - target[2],
                ]
            )

        def jacobian(parameters):
            return np.array(
                [
                    [2 * parameters[0], 0.0, 0.0],
                    [0.0, np.cos(parameters[1]), 0.0],
                    [0.0, 0.0, 1.0],
                ]
            )

        theta, objective, info = levenberg_marquardt(
            residual, jacobian, np.array([0.1, -1.0, 0.0]), max_iter=100, tol=1e-10
        )
        self.assertLess(objective, 1e-15)
        self.assertAlmostEqual(theta[0], 1.5, places=7)
        self.assertAlmostEqual(theta[2], 0.25, places=7)
        self.assertAlmostEqual(np.sin(theta[1]), np.sin(-2.0), places=7)
        self.assertTrue(info["converged"])

    def test_minimize_residual_recovers_published_field(self):
        field = get_known_field("e")
        theta_x = theta_from_matrix(field["mx"], 1)
        theta_y = theta_from_matrix(field["my"], 1)
        fit = minimize_residual(1, theta_x, theta_y)
        self.assertLess(fit["residual_norm"], 1e-10)
        # a random start also reaches a (generically different) exact solution
        rng = np.random.default_rng(0)
        fit = minimize_residual(1, rng.standard_normal(12), rng.standard_normal(12))
        self.assertLess(fit["residual_norm"], 1e-8)

    def test_fix_gauges(self):
        field = get_known_field("e")
        theta_x = theta_from_matrix(field["mx"], 1)
        theta_y = theta_from_matrix(field["my"], 1)
        gauged_x, gauged_y, info = fix_gauges(theta_x, theta_y, 1)
        # the published e field already has maximal coefficient magnitude 2 in MY;
        # the anchoring also fixes the sign of the largest coefficient.
        np.testing.assert_allclose(gauged_x, theta_x / np.max(np.abs(theta_x)))
        np.testing.assert_allclose(np.abs(gauged_y), np.abs(theta_y) / np.max(np.abs(theta_y)))
        self.assertEqual(gauged_x[info["anchor_x"]], 1.0)
        self.assertEqual(gauged_y[info["anchor_y"]], 1.0)
        self.assertAlmostEqual(info["scale_x"], 1.0)
        self.assertAlmostEqual(info["scale_y"], -2.0)
        scaled_x, scaled_y, info = fix_gauges(5.0 * theta_x, -3.0 * theta_y, 1)
        self.assertAlmostEqual(info["scale_x"], 5.0)
        self.assertAlmostEqual(info["scale_y"], 6.0)
        np.testing.assert_allclose(gauged_x, scaled_x)
        np.testing.assert_allclose(gauged_y, scaled_y)


class TestRationalize(unittest.TestCase):
    def test_roundtrip_published_fields(self):
        rng = np.random.default_rng(11)
        for field in KNOWN_FIELDS:
            for key in ("mx", "my"):
                matrix = field[key]
                theta = theta_from_matrix(matrix, field["degree"])
                noisy = theta + rng.standard_normal(theta.size) * 1e-13
                reconstructed, diagnostics = rationalize_matrix(
                    noisy,
                    field["degree"],
                    max_denominator=10**6,
                    tol=1e-9,
                )
                self.assertIsNotNone(
                    reconstructed,
                    f"{field['name']} {key}: {diagnostics.get('reason')}",
                )
                self.assertEqual(
                    reconstructed,
                    canonical_primitive_matrix(matrix, field["degree"]),
                    f"{field['name']} {key}",
                )
                self.assertLess(diagnostics["reconstruction_error"], 1e-10)

    def test_recovers_half_coefficient(self):
        field = get_known_field("zeta(2)")
        theta = theta_from_matrix(field["my"], 2)
        recovered, diagnostics = rationalize_vector(theta, max_denominator=10**6, tol=1e-10)
        self.assertIsNotNone(recovered, diagnostics.get("reason"))
        values = [sympy.Rational(value) for value in recovered]
        self.assertIn(sympy.Rational(-1, 2), values)
        self.assertEqual(diagnostics["max_denominator_used"], 2)

    def test_rejects_irrational_vector(self):
        values = np.array([np.sqrt(2.0), np.sqrt(3.0), np.sqrt(5.0), np.sqrt(7.0)])
        recovered, diagnostics = rationalize_vector(
            values, max_denominator=10**6, tol=1e-13
        )
        self.assertIsNone(recovered)
        self.assertIn("reason", diagnostics)

    def test_common_denominator_reported(self):
        values = np.array([0.5, -1.0 / 3.0, 2.0, 1.5])
        recovered, diagnostics = rationalize_vector(values, max_denominator=1000, tol=1e-12)
        self.assertIsNotNone(recovered)
        self.assertEqual(diagnostics["max_denominator_used"], 6)
        self.assertEqual(recovered, [sympy.Rational(1, 2), sympy.Rational(-1, 3), sympy.Integer(2), sympy.Rational(3, 2)])


class TestExact(unittest.TestCase):
    def test_published_fields_verify_exactly(self):
        results = verify_known_fields()
        self.assertEqual(len(results), 4)
        for result in results:
            self.assertTrue(result["verified"], result["name"])
            self.assertLess(result["residual_norm"], 1e-12)

    def test_deliberately_wrong_matrix_fails(self):
        field = get_known_field("e")
        wrong_my = field["my"].copy()
        wrong_my[0, 0] += X
        self.assertFalse(verify_conservative(field["mx"], wrong_my))
        wrong_mx = field["mx"].copy()
        wrong_mx[0, 1] += 1
        self.assertFalse(verify_conservative(wrong_mx, field["my"]))

    def test_completion_of_e_fixture(self):
        field = get_known_field("e")
        completed, diagnostics = complete_second_matrix(
            field["mx"], 1, return_diagnostics=True
        )
        self.assertIsNotNone(completed, diagnostics.get("reason"))
        self.assertEqual(diagnostics["nullspace_dimension"], 1)
        self.assertTrue(diagnostics["verified"])
        self.assertTrue(verify_conservative(field["mx"], completed))
        ratio = proportional_ratio(completed, field["my"])
        self.assertIsNotNone(ratio)
        self.assertNotEqual(ratio, 0)

    def test_completion_of_zeta3_fixture(self):
        field = get_known_field("zeta(3)")
        start = time.perf_counter()
        completed, diagnostics = complete_second_matrix(
            field["mx"], 6, return_diagnostics=True
        )
        runtime = time.perf_counter() - start
        self.assertIsNotNone(completed, diagnostics.get("reason"))
        self.assertEqual(diagnostics["nullspace_dimension"], 1)
        self.assertTrue(diagnostics["verified"])
        self.assertLess(runtime, 30.0)
        self.assertTrue(verify_conservative(field["mx"], completed))

    def test_complete_first_matrix_fallback(self):
        field = get_known_field("e")
        completed, diagnostics = complete_first_matrix(
            field["my"], 1, return_diagnostics=True
        )
        self.assertIsNotNone(completed, diagnostics.get("reason"))
        self.assertTrue(verify_conservative(completed, field["my"]))
        ratio = proportional_ratio(completed, field["mx"])
        self.assertIsNotNone(ratio)

    def test_completion_wrong_first_matrix(self):
        field = get_known_field("e")
        wrong = field["mx"].copy()
        wrong[0, 0] += X  # (0,0) is identically zero in the e fixture
        self.assertFalse(verify_conservative(wrong, field["my"]))
        completed = complete_second_matrix(wrong, 1)
        self.assertIsNone(completed)

    def test_nondegeneracy_checks(self):
        field = get_known_field("e")
        checks = nondegeneracy_checks(field["mx"], field["my"])
        self.assertFalse(checks["degenerate"])
        self.assertTrue(checks["both_nonzero"])
        self.assertTrue(checks["not_both_constant"])
        self.assertTrue(checks["det_mx_nonzero"])
        self.assertTrue(checks["det_my_nonzero"])
        self.assertFalse(checks["pure_gauge"])
        self.assertEqual(checks["reasons"], [])

        zero_field = nondegeneracy_checks(sympy.zeros(2, 2), sympy.zeros(2, 2))
        self.assertTrue(zero_field["degenerate"])
        self.assertIn("MX is the zero matrix", zero_field["reasons"])
        self.assertIn("det(MX) is identically zero", zero_field["reasons"])

        constant = sympy.Matrix([[1, 0], [0, 1]])
        constant_field = nondegeneracy_checks(constant, sympy.Matrix([[0, 1], [1, 0]]))
        self.assertTrue(constant_field["degenerate"])
        self.assertIn("both matrices are constant", constant_field["reasons"])

    def test_pure_gauge_fixture(self):
        # S = [[1, y], [x, 1 + x*y]] has det(S) = 1, so S^-1 S(x+1, y) and
        # S^-1 S(x, y+1) are polynomial matrices forming a coboundary CMF.
        mx = sympy.Matrix([[1 - Y, -Y**2], [1, 1 + Y]])
        my = sympy.Matrix([[1, 1], [0, 1]])
        self.assertTrue(verify_conservative(mx, my))
        detection = detect_pure_gauge(mx, my)
        self.assertTrue(detection["detected"])
        self.assertEqual(detection["s_degree"], 2)
        checks = nondegeneracy_checks(mx, my)
        self.assertTrue(checks["trivial"])
        self.assertTrue(checks["pure_gauge"])
        self.assertFalse(checks["degenerate"])

    def test_gauge_equivalence_certificate(self):
        field = get_known_field("e")
        recovered_mx = sympy.Matrix([[0, -X - 1], [-1, -X - Y - 1]])
        recovered_my = sympy.Matrix([[1, X + 1], [1, X + Y + 2]])
        # sanity: the recovered field is an exact CMF
        self.assertTrue(verify_conservative(recovered_mx, recovered_my))
        certificate = gauge_equivalence_search(
            recovered_mx, recovered_my, field["mx"], field["my"], max_coeff=1
        )
        self.assertTrue(certificate["found"])
        self.assertEqual(certificate["G"], sympy.Matrix([[-1, 0], [0, 1]]))
        self.assertEqual(certificate["scale_x"], 1)
        self.assertEqual(certificate["scale_y"], -1)
        # and it is not gauge-equivalent to a different published field
        pi_field = get_known_field("pi")
        self.assertFalse(
            gauge_equivalence_search(
                recovered_mx, recovered_my, pi_field["mx"], pi_field["my"], max_coeff=1
            )["found"]
        )


if __name__ == "__main__":
    unittest.main()
