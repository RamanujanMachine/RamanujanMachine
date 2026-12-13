"""
Tests for the incremental signed-RCF extraction in ``ramanujan/utils/mobius.py``
(issue #34, prerequisite of the streaming modular sieve).

Run from the worktree root::

    python -m unittest tests.test_esma_incremental_extraction -v
"""

import os
import sys
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

import mpmath  # noqa: E402
import sympy  # noqa: E402

from ramanujan.utils.mobius import GeneralizedContinuedFraction, SimpleContinuedFraction  # noqa: E402


# Using sympy's own constants keeps this test independent of ``ramanujan.constants`` (which
# needs the separate SymPy >= 1.13 import fix in tests/test_constants.py).
CONSTANTS = {
    'e': sympy.E,
    'pi': sympy.pi,
    'catalan': sympy.Catalan,
    'golden_ratio': sympy.GoldenRatio,
}
SIGN_PERIODS = ([1], [-1], [1, -1], [-1, 1], [1, 1, -1], [-1, -1, 1, 1], [1, -1, -1, 1])
DEPTHS = (20, 30, 40)


def make_const_gen(constant):
    """A ``const_gen`` callable like the one ESMA builds with ``lambdify`` (mpmath)."""
    return lambda: mpmath.mpf(str(constant.evalf(500)))


def make_b(sign_period, depth):
    b_ = (list(sign_period) * ((depth // len(sign_period)) + 1))[:depth]
    return b_


class IncrementalExtractionTests(unittest.TestCase):

    def test_generator_equals_batch(self):
        for name in CONSTANTS:
            constant = CONSTANTS[name]
            with mpmath.workdps(500):
                for depth in DEPTHS:
                    for period in SIGN_PERIODS:
                        const_gen = make_const_gen(constant)
                        b_ = make_b(period, depth)
                        batch = GeneralizedContinuedFraction.from_irrational_constant(
                            const_gen=const_gen, b_=b_)
                        incremental = list(GeneralizedContinuedFraction.iter_from_irrational_constant(
                            const_gen=const_gen, b_=b_))
                        self.assertEqual(incremental, batch.a_,
                                         msg='constant=%s depth=%d period=%r' % (name, depth, period))
                        self.assertEqual(len(incremental), depth)
                        self.assertTrue(all(isinstance(term, int) for term in incremental))

    def test_partial_consumption_is_a_prefix(self):
        constant = CONSTANTS['e']
        with mpmath.workdps(500):
            const_gen = make_const_gen(constant)
            b_ = make_b([1, -1], 40)
            batch = GeneralizedContinuedFraction.from_irrational_constant(const_gen=const_gen, b_=b_).a_
            iterator = GeneralizedContinuedFraction.iter_from_irrational_constant(
                const_gen=const_gen, b_=b_)
            partial = [next(iterator) for _ in range(13)]
            self.assertEqual(partial, batch[:13])

    def test_generator_raises_zerodivision_like_batch(self):
        # A rational "constant" makes the transform hit a pole; the batch version raises
        # ZeroDivisionError, and the generator must raise it while iterating at the same
        # term position.
        with mpmath.workdps(500):
            def rational_gen():
                return mpmath.mpf(2)

            b_ = [1] * 8
            with self.assertRaises(ZeroDivisionError):
                GeneralizedContinuedFraction.from_irrational_constant(const_gen=rational_gen, b_=b_)
            produced = []
            with self.assertRaises(ZeroDivisionError):
                for term in GeneralizedContinuedFraction.iter_from_irrational_constant(
                        const_gen=rational_gen, b_=b_):
                    produced.append(term)
            # the first term is always extracted before the pole is hit
            self.assertEqual(produced, [2])

    def test_batch_still_returns_gcf_object(self):
        constant = CONSTANTS['pi']
        with mpmath.workdps(500):
            b_ = [1] * 15
            gcf = GeneralizedContinuedFraction.from_irrational_constant(const_gen=make_const_gen(constant),
                                                                        b_=b_)
            self.assertIsInstance(gcf, GeneralizedContinuedFraction)
            self.assertEqual(gcf.b_, b_)
            self.assertEqual(len(gcf.a_), 15)

    def test_simple_continued_fraction_unchanged(self):
        constant = CONSTANTS['e']
        with mpmath.workdps(500):
            simple = SimpleContinuedFraction.from_irrational_constant(const_gen=make_const_gen(constant), n=12)
            self.assertEqual(simple.a_, [2, 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8])

    def test_known_e_conjecture_hits_expected_lfsr(self):
        """End-to-end sanity: a known e conjecture yields the expected short LFSR.

        ``e/(e-1) = 1 + 1/(2 + 3/(2 + 5/(2 + 7/(...))))`` with sign period ``[1, -1]``;
        its term sequence is ``1, 2, 3, 2, 5, 2, 7, 2, ...`` with LFSR ``[1, 0, -2, 0, 1]``
        (this is one of the results APITesting verifies with the full search engine).
        """
        sys.path.insert(0, os.path.join(REPO_ROOT, 'ESMA'))
        import modular_bm  # noqa: E402
        from sympy import lambdify  # noqa: E402
        constant = CONSTANTS['e']
        lhs = constant / (constant - 1)
        const_gen = lambdify((), lhs, modules='mpmath')
        with mpmath.workdps(500):
            b_ = ([1, -1] * 60)[:105]
            terms = list(GeneralizedContinuedFraction.iter_from_irrational_constant(
                const_gen=const_gen, b_=b_))
            self.assertNotIn(0, terms)
            self.assertEqual(terms[:8], [1, 2, 3, 2, 5, 2, 7, 2])
            coeffs = modular_bm.berlekamp_massey_mod(terms, 199)
            while coeffs and coeffs[-1] == 0:
                coeffs.pop()
            self.assertEqual(coeffs, [1, 0, -2, 0, 1])


if __name__ == '__main__':
    unittest.main()
