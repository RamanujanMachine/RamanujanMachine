"""
Tests for ``ESMA/canonical_lhs.py`` - exact integer canonical LHS generation (issue #34,
item 1) - plus the Möbius-orbit tooling from ``ESMA/mobius_orbit.py`` (issue #34, item 3).

The Möbius tests live here (rather than in a separate module) because they test tooling
about the very same LHS search space; no extra test module is part of the issue #34 file
allow-list.

Run from the worktree root::

    python -m unittest tests.test_esma_canonical_lhs -v

Set ``ESMA_SLOW_TESTS=1`` to also compare against the legacy enumeration for
``poly_deg=1, coeff_lim=3`` (the legacy path takes ~40-50 s on this machine).
"""

import itertools
import os
import sys
import time
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ESMA_DIR = os.path.join(REPO_ROOT, 'ESMA')
for path in (REPO_ROOT, ESMA_DIR):
    if path not in sys.path:
        sys.path.insert(0, path)

import mpmath  # noqa: E402
import sympy  # noqa: E402
from sympy import lambdify  # noqa: E402

import canonical_lhs  # noqa: E402
import mobius_orbit  # noqa: E402

# Using ``sympy.E`` directly keeps this test independent of ``ramanujan.constants``
# (which needs the separate SymPy >= 1.13 import fix in tests/test_constants.py).
E = sympy.E


def numeric_values(expressions, dps=60):
    """Evaluate sympy expressions containing a constant to mpmath numbers at high dps."""
    values = []
    with mpmath.workdps(dps):
        for expression in expressions:
            values.append(lambdify((), expression, modules='mpmath')())
    values.sort()
    return values


def distinct_value_keys(expressions, dps=60):
    keys = set()
    with mpmath.workdps(dps):
        for expression in expressions:
            keys.add(mpmath.nstr(lambdify((), expression, modules='mpmath')(), 40))
    return keys


def legacy_lhs_set(poly_deg, coeff_lim, const=E):
    """The legacy (sympy.simplify based) LHS enumeration of ``SignedRcfEnumeration``."""
    from enumerate_over_signed_rcf import SignedRcfEnumeration
    enum = SignedRcfEnumeration(sym_constant=const, cycle_len_range=None,
                                coefficients_limit=coeff_lim, poly_deg=poly_deg,
                                do_print=False, lhs_enumeration='legacy')
    return enum.create_rational_variations_enum()


def extract_terms(constant_value, b_):
    """Signed-RCF terms of ``const_gen() == constant_value`` for sign sequence ``b_``."""
    from ramanujan.utils.mobius import GeneralizedContinuedFraction
    const_gen = lambda: constant_value  # noqa: E731  (mpmath value already computed)
    return GeneralizedContinuedFraction.iter_from_irrational_constant(const_gen=const_gen, b_=b_)


class CanonicalizationTests(unittest.TestCase):

    def test_invalid_pairs(self):
        self.assertIsNone(canonical_lhs.canonicalize_pair((0, 0), (1, 1)))
        self.assertIsNone(canonical_lhs.canonicalize_pair((1, 1), (0, 0)))
        self.assertIsNone(canonical_lhs.canonicalize_pair((0,), (1, 1)))
        self.assertIsNone(canonical_lhs.canonicalize_pair((0, 2), (0, 4)))  # 2x/4x == 1/2
        self.assertIsNone(canonical_lhs.canonicalize_pair((2, 2), (1, 1)))  # constant ratio
        # a non-constant polynomial LHS (constant denominator) is legal
        self.assertEqual(canonical_lhs.canonicalize_pair((3,), (0, 1)), ((3,), (0, 1)))  # 3/x
        self.assertEqual(canonical_lhs.canonicalize_pair((2, 2), (2,)), ((1, 1), (1,)))
        self.assertEqual(canonical_lhs.canonicalize_pair((-2, -2), (-2,)), ((1, 1), (1,)))

    def test_gcd_and_content_reduction(self):
        self.assertEqual(canonical_lhs.canonicalize_pair((2, 2), (4, 8)), ((1, 1), (2, 4)))
        self.assertEqual(canonical_lhs.canonicalize_pair((6, 6), (9, 9)), None)  # constant
        self.assertEqual(canonical_lhs.canonicalize_pair((-2, -2), (-2, 2)),
                         canonical_lhs.canonicalize_pair((-1, -1), (-1, 1)))

    def test_sign_identification(self):
        # f and -f are the same search candidate (the legacy search stores abs(f))
        pair = canonical_lhs.canonicalize_pair((1, 1), (1, -1))
        self.assertEqual(pair, canonical_lhs.canonicalize_pair((-1, -1), (-1, 1)))
        self.assertEqual(pair, canonical_lhs.canonicalize_pair((-1, -1), (1, -1)))
        self.assertEqual(pair, canonical_lhs.canonicalize_pair((1, 1), (-1, 1)))
        self.assertGreater(pair[0][-1], 0)
        self.assertGreater(pair[1][-1], 0)

    def test_idempotent(self):
        for raw in itertools.product(range(-3, 4), repeat=4):
            pair = canonical_lhs.canonicalize_pair(raw[:2], raw[2:])
            if pair is None:
                continue
            self.assertEqual(canonical_lhs.canonicalize_pair(*pair), pair)

    def test_min_degree_filter(self):
        # actual degrees (not the nominal length) are enforced
        self.assertIsNone(canonical_lhs.canonicalize_pair((1, 1), (1,), min_degree=1))
        self.assertIsNone(canonical_lhs.canonicalize_pair((1,), (1, 1), min_degree=1))
        self.assertIsNotNone(canonical_lhs.canonicalize_pair((1, 1), (1, 2), min_degree=1))
        with self.assertRaises(ValueError):
            canonical_lhs.canonicalize_pair((1, 1), (1, 2), min_degree=-1)


class EnumerationTests(unittest.TestCase):

    EXPECTED_COUNTS = {(1, 1): 12, (1, 2): 112, (1, 3): 504, (2, 1): 132}

    def test_counts(self):
        for (poly_deg, coeff_lim), expected in self.EXPECTED_COUNTS.items():
            pairs = canonical_lhs.canonical_pairs(poly_deg, coeff_lim)
            self.assertEqual(len(pairs), expected,
                             msg='canonical pair count for (%d, %d)' % (poly_deg, coeff_lim))

    def test_bfs_ordering(self):
        pairs = canonical_lhs.canonical_pairs(2, 2)
        heights = [canonical_lhs.pair_height(pair) for pair in pairs]
        self.assertEqual(heights, sorted(heights))
        self.assertEqual(min(heights), 1)
        self.assertEqual(max(heights), 2)

    def test_deterministic(self):
        self.assertEqual(canonical_lhs.canonical_pairs(1, 3),
                         canonical_lhs.canonical_pairs(1, 3))

    def test_pairs_are_canonical_fixed_points(self):
        pairs = canonical_lhs.canonical_pairs(2, 1)
        self.assertEqual(len(pairs), len(set(pairs)))
        for pair in pairs:
            self.assertEqual(canonical_lhs.canonicalize_pair(*pair), pair)
            numer, denom = pair
            self.assertLessEqual(max(abs(c) for c in numer + denom), 1)
            self.assertLessEqual(len(numer) - 1, 2)
            self.assertLessEqual(len(denom) - 1, 2)
            self.assertFalse(len(numer) == 1 and len(denom) == 1)

    def test_min_degree_enumeration(self):
        pairs = canonical_lhs.canonical_pairs(1, 1, min_degree=1)
        self.assertEqual(len(pairs), 6)
        for numer, denom in pairs:
            self.assertGreaterEqual(len(numer) - 1, 1)
            self.assertGreaterEqual(len(denom) - 1, 1)

    def test_speed_target(self):
        # target from the issue: poly_deg=1, coeff_lim=3 well under 2 seconds
        start = time.time()
        expressions = canonical_lhs.create_canonical_lhs_enumeration(1, 3, symbol=E)
        elapsed = time.time() - start
        self.assertEqual(len(expressions), 504)
        self.assertLess(elapsed, 2.0, msg='canonical enumeration took %.2fs' % elapsed)

    def test_expression_enumeration_shape(self):
        expressions = canonical_lhs.create_canonical_lhs_enumeration(1, 1)
        self.assertEqual(len(expressions), 12)
        self.assertTrue(all(expression.has(sympy.Abs) for expression in expressions))
        with_e = canonical_lhs.create_canonical_lhs_enumeration(1, 1, symbol=E)
        self.assertEqual(len(with_e), 12)

    def test_legacy_min_deg_is_documented_bug(self):
        # The legacy filter len(numer) >= min_deg+1 is always true; canonical mode fixes it.
        from enumerate_over_signed_rcf import SignedRcfEnumeration
        x = sympy.Symbol('x')
        enum_legacy = SignedRcfEnumeration(sym_constant=x, cycle_len_range=None,
                                           coefficients_limit=1, poly_deg=1, min_deg=1,
                                           do_print=False, lhs_enumeration='legacy')
        legacy = enum_legacy.create_rational_variations_enum()
        canonical = canonical_lhs.create_canonical_lhs_enumeration(1, 1, min_degree=1, symbol=x)
        self.assertEqual(len(canonical), 6)   # no constant numerator/denominator
        self.assertGreater(len(legacy), len(canonical))


class LegacyEquivalenceTests(unittest.TestCase):
    """Canonical and legacy enumerations describe the same set of LHS *functions*."""

    def assert_same_function_set(self, poly_deg, coeff_lim):
        legacy = legacy_lhs_set(poly_deg, coeff_lim)
        canonical = canonical_lhs.create_canonical_lhs_enumeration(poly_deg, coeff_lim, symbol=E)
        legacy_keys = distinct_value_keys(legacy)
        canonical_keys = distinct_value_keys(canonical)
        # both enumerate the same set of rational functions (evaluated at the constant)
        self.assertEqual(legacy_keys, canonical_keys)
        # the legacy enumeration is known to contain structural duplicates (the same
        # rational function represented in different ways); the canonical enumeration
        # contains exactly one expression per distinct value.
        self.assertEqual(len(canonical), len(canonical_keys))
        self.assertGreaterEqual(len(legacy), len(canonical))
        return len(legacy), len(canonical)

    def test_small_configurations(self):
        # (legacy structural expressions, canonical distinct functions)
        expected = {(1, 1): (12, 12), (1, 2): (114, 112), (2, 1): (135, 132)}
        for (poly_deg, coeff_lim), counts in expected.items():
            with self.subTest(poly_deg=poly_deg, coeff_lim=coeff_lim):
                self.assertEqual(self.assert_same_function_set(poly_deg, coeff_lim), counts)

    @unittest.skipUnless(os.environ.get('ESMA_SLOW_TESTS'), 'set ESMA_SLOW_TESTS=1 to run')
    def test_poly_deg_1_coeff_lim_3(self):
        self.assertEqual(self.assert_same_function_set(1, 3), (512, 504))


class MobiusOrbitTests(unittest.TestCase):
    """Möbius-orbit tooling: group properties and the numerical non-reduction demonstration."""

    @staticmethod
    def matrix_product(left, right):
        a, b, c, d = left
        e, f, g, h = right
        return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)

    def test_apply_mobius_basics(self):
        x = sympy.Symbol('x')
        self.assertEqual(mobius_orbit.apply_mobius(1 / x, 0, 1, 1, 0), x)
        self.assertEqual(mobius_orbit.apply_mobius(x, 1, 1, 0, 1), x + 1)
        with self.assertRaises(ValueError):
            mobius_orbit.apply_mobius(x, 1, 2, 2, 4)  # singular

    def test_group_action_composition(self):
        """Applying transforms successively == applying the matrix product."""
        x = sympy.Symbol('x')
        functions = [(x + 1) / (x - 1), 1 / x, x / (x + 2), (x ** 2 - 1) / (x + 3)]
        matrices = [(1, 1, 0, 1), (0, 1, 1, 0), (2, 1, 1, 1), (-1, 0, 1, 2), (1, 2, 3, 4)]
        for function in functions:
            for left in matrices:
                for right in matrices:
                    product = self.matrix_product(left, right)
                    if product[0] * product[3] - product[1] * product[2] == 0:
                        continue
                    composed = mobius_orbit.apply_mobius(
                        mobius_orbit.apply_mobius(function, *left), *right)
                    direct = mobius_orbit.apply_mobius(function, *product)
                    self.assertEqual(mobius_orbit.canonical_function_pair(composed),
                                     mobius_orbit.canonical_function_pair(direct))

    def test_group_action_inverse(self):
        x = sympy.Symbol('x')
        function = (2 * x + 1) / (3 * x + 2)
        for a, b, c, d in [(1, 1, 0, 1), (0, 1, 1, 0), (1, 0, 0, 1)]:
            inverse = (d, -b, -c, a)
            self.assertEqual(mobius_orbit.apply_mobius(
                mobius_orbit.apply_mobius(function, a, b, c, d), *inverse), function)

    def test_orbit_properties(self):
        x = sympy.Symbol('x')
        function = (x + 1) / (x - 1)
        orbit = mobius_orbit.mobius_orbit(function, limit=2)
        self.assertIn(function, orbit)
        self.assertEqual(orbit, mobius_orbit.mobius_orbit(function, limit=2))  # deterministic
        self.assertEqual(len(orbit), len(set(orbit)))
        # every orbit member is numerically f(T(x0)) for some integer matrix in the window
        with mpmath.workdps(50):
            x0 = mpmath.mpf('2.3456789')
            direct = set()
            for a, b, c, d in itertools.product(range(-2, 3), repeat=4):
                if a * d - b * c == 0 or c * x0 + d == 0:
                    continue
                argument = (a * x0 + b) / (c * x0 + d)
                direct.add(mpmath.nstr((argument + 1) / (argument - 1), 30))
            orbit_values = set()
            for member in orbit:
                evaluated = lambdify((x,), member, modules='mpmath')(x0)
                orbit_values.add(mpmath.nstr(evaluated, 30))
        self.assertEqual(orbit_values, direct)

    def test_orbit_contains_only_distinct_functions(self):
        x = sympy.Symbol('x')
        orbit = mobius_orbit.mobius_orbit((x + 1) / (x - 1), limit=1)
        pairs = [mobius_orbit.canonical_function_pair(expression) for expression in orbit]
        self.assertEqual(len(pairs), len(set(pairs)))

    def test_canonical_representative(self):
        x = sympy.Symbol('x')
        function = (x + 1) / (x - 1)
        orbit = mobius_orbit.mobius_orbit(function, limit=2)
        representative = mobius_orbit.canonical_mobius_rep(function, limit=2)
        self.assertIn(representative, orbit)
        self.assertEqual(representative, mobius_orbit.canonical_mobius_rep(function, limit=2))
        # documented limitation: deterministic for a fixed window, but the finite window
        # orbit is not a group orbit, so the representative is not a quotient invariant.

    # ------------------------------------------- numerical demonstration (item 3)

    def test_mobius_quotient_is_not_a_valid_reduction(self):
        """
        For a fixed constant c, replacing f by f∘T changes the LHS from f(c) to f(T(c)),
        which is a different number: dropping orbit members would drop conjectures.
        """
        x = sympy.Symbol('x')
        function = x / (x - 1)                 # known e LHS (E/(E-1) is a verified result)
        transformed = mobius_orbit.apply_mobius(function, 1, 1, 0, 1)  # f(x+1)
        with mpmath.workdps(80):
            e_value = mpmath.mpf(str(E.evalf(80)))
            f_e = lambdify((x,), function, modules='mpmath')(e_value)
            g_e = lambdify((x,), transformed, modules='mpmath')(e_value)
            # f(e) != f(e+1), and the difference is macroscopic (not a rounding artefact),
            # so a conjecture for the transformed LHS cannot be deduced from the original.
            self.assertGreater(abs(f_e - g_e), mpmath.mpf('1e-10'))

    def test_T_of_constant_differs_from_constant(self):
        """T(c) != c for every non-identity integer Möbius transform with small entries."""
        with mpmath.workdps(80):
            e_value = mpmath.mpf(str(E.evalf(80)))
            checked = 0
            for a, b, c, d in itertools.product(range(-2, 3), repeat=4):
                if a * d - b * c == 0:
                    continue
                if b == 0 and c == 0 and a == d:  # proportional to the identity
                    continue
                transformed = (a * e_value + b) / (c * e_value + d)
                self.assertGreater(abs(transformed - e_value), mpmath.mpf('1e-40'),
                                   msg='matrix %r fixes e' % ((a, b, c, d),))
                checked += 1
            self.assertGreater(checked, 0)

    def test_transformed_lhs_is_a_different_conjecture(self):
        """
        A Möbius-related LHS is a conjecture about a *different number*: with the same sign
        period the signed-RCF term sequence (and hence the discovered RHS series) differs,
        so the original conjecture does not transfer and the candidate is not redundant.
        """
        x = sympy.Symbol('x')
        discovered_lhs = x / (x - 1)            # verified e result: e/(e-1) = 1+1/(2+3/(2+...))
        transformed_lhs = mobius_orbit.apply_mobius(discovered_lhs, 1, 1, 0, 1)  # (x+1)/x
        self.assertTrue(mobius_orbit.same_mobius_orbit(discovered_lhs, transformed_lhs))
        with mpmath.workdps(500):
            e_value = mpmath.mpf(str(E.evalf(500)))
            b_ = ([1, -1] * 60)[:105]
            discovered_terms = list(extract_terms(
                lambdify((x,), discovered_lhs, 'mpmath')(e_value), b_))
            transformed_terms = list(extract_terms(
                lambdify((x,), transformed_lhs, 'mpmath')(e_value), b_))
            # the transformed candidate is a genuinely different conjecture ...
            self.assertNotEqual(discovered_terms[:10], transformed_terms[:10])
            # ... and the original RHS value is not the transformed LHS value
            original_value = lambdify((x,), discovered_lhs, 'mpmath')(e_value)
            transformed_value = lambdify((x,), transformed_lhs, 'mpmath')(e_value)
            self.assertGreater(abs(mpmath.mpf(str(transformed_value)) - mpmath.mpf(str(original_value))),
                               mpmath.mpf('1e-10'))

    def test_same_mobius_orbit(self):
        x = sympy.Symbol('x')
        function = (x + 1) / (x - 1)
        for matrix in [(1, 1, 0, 1), (0, 1, 1, 0), (2, 1, 1, 1)]:
            transformed = mobius_orbit.apply_mobius(function, *matrix)
            self.assertTrue(mobius_orbit.same_mobius_orbit(function, transformed))
        # different rational-map degree => different orbit
        self.assertFalse(mobius_orbit.same_mobius_orbit(x, x ** 3, limit=2))
        self.assertFalse(mobius_orbit.same_mobius_orbit((x ** 2 + 1) / (x + 1), x, limit=2))

    def test_classify_results_in_orbits(self):
        x = sympy.Symbol('x')
        e = E

        def at_constant(function):
            """LHS expression as ESMA would store it (function evaluated at e)."""
            return function.subs(x, e)

        results = [
            [at_constant(x / (x - 1)), [1, -1], [1, 0, -2, 0, 1], [1, 0, -2, 0, 1]],
            [at_constant(x - 1), [-1, 1], [1, 0, -2, 0, 1], [1, 0, -2, 0, 1]],
            [at_constant(1 / (x - 1)), [-1, 1], [1, 0, -2, 0, 1], [1, 0, -2, 0, 1]],
            [at_constant((x ** 2 + 1) / (x + 1)), [1, 1], [1, 0, 0], [1, 0, 0]],
            [at_constant((x ** 2 + 1) / (x ** 2 + x)), [1, 1], [1, 0, 0], [1, 0, 0]],
        ]
        groups = mobius_orbit.classify_results_in_orbits(results)
        # report only: nothing is filtered, every result index appears exactly once
        grouped_indices = sorted(index for indices in groups.values() for index in indices)
        self.assertEqual(grouped_indices, list(range(len(results))))
        group_of = {}
        for rep, indices in groups.items():
            for index in indices:
                group_of[index] = rep
        # degree 1/1 LHS functions are all related by a Möbius transform with rational
        # (hence integer after scaling) coefficients -> one group
        self.assertEqual(group_of[0], group_of[1])
        self.assertEqual(group_of[0], group_of[2])
        # (x^2+1)/(x^2+x) = f((x-1)/(x+1)) for f=(x^2+1)/(x+1): the two degree-2 LHS
        # functions are in the same orbit, different from the degree-1 group
        self.assertEqual(group_of[3], group_of[4])
        self.assertNotEqual(group_of[3], group_of[0])
        self.assertEqual(len(groups), 2)


if __name__ == '__main__':
    unittest.main()
