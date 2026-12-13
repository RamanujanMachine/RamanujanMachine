import unittest

import mpmath
import sympy

from ramanujan.constants import Khinchin, g_const_dict
from ramanujan.utils.utils import create_mpf_const_generator


class ConstantsTests(unittest.TestCase):
    """
    Regression tests for issue #36: ramanujan.constants must import on modern SymPy versions.

    SymPy removed ``with_metaclass`` from ``sympy.core.compatibility`` (deprecated since 1.10,
    removed in 1.13), which made ``import ramanujan.constants`` fail with:
        ImportError: cannot import name 'with_metaclass' from 'sympy.core.compatibility'
    """

    def test_g_const_dict_is_importable(self):
        # Reaching this line is the regression check: the module used to fail at import time.
        expected_constants = {
            'zeta', 'e', 'pi', 'pi_sqared', 'catalan', 'golden_ratio',
            'khinchin', 'euler-mascheroni', 'pi-acosh_2', 'polygamma',
        }
        self.assertEqual(set(g_const_dict.keys()), expected_constants)

    def test_khinchin_is_a_sympy_singleton(self):
        self.assertIs(sympy.S.Khinchin, Khinchin())
        self.assertIs(Khinchin(), Khinchin())
        self.assertIs(Khinchin._instance, Khinchin())
        self.assertIs(g_const_dict['khinchin'], sympy.S.Khinchin)
        self.assertIsInstance(sympy.S.Khinchin, Khinchin)
        self.assertEqual(str(sympy.S.Khinchin), 'K')
        self.assertEqual(sympy.S.Khinchin._latex(None), r"\Kai")

    def test_khinchin_number_symbol_flags(self):
        khinchin = sympy.S.Khinchin
        self.assertTrue(khinchin.is_real)
        self.assertTrue(khinchin.is_positive)
        self.assertFalse(khinchin.is_negative)
        self.assertTrue(khinchin.is_number)
        self.assertIsNone(khinchin.is_irrational)

    def test_khinchin_value_matches_mpmath(self):
        with mpmath.workdps(50):
            expected = mpmath.khinchin(1, 50)
            # create_mpf_const_generator falls back to Khinchin.mpf_val, since SymPy>=1.13
            # cannot lambdify this custom NumberSymbol.
            actual = create_mpf_const_generator([sympy.S.Khinchin])[0]()
            self.assertEqual(mpmath.nstr(actual, 30), mpmath.nstr(expected, 30))

    def test_constant_generator_evaluates_standard_constants(self):
        names = ['e', 'pi', 'pi_sqared', 'catalan', 'golden_ratio', 'euler-mascheroni', 'pi-acosh_2']
        with mpmath.workdps(40):
            generators = create_mpf_const_generator([g_const_dict[name] for name in names])
            values = [generator() for generator in generators]

        self.assertEqual(len(values), len(names))
        for name, value in zip(names, values):
            self.assertTrue(mpmath.isfinite(value), '{} did not evaluate to a finite value'.format(name))
            self.assertGreater(value, 0, '{} should be positive'.format(name))

        values_by_name = dict(zip(names, values))
        self.assertAlmostEqual(float(values_by_name['e']), float(mpmath.e), places=12)
        self.assertAlmostEqual(float(values_by_name['pi']), float(mpmath.pi), places=12)
        self.assertAlmostEqual(
            float(values_by_name['golden_ratio']), float((1 + mpmath.sqrt(5)) / 2), places=12)
        self.assertAlmostEqual(
            float(values_by_name['pi_sqared']), float(mpmath.pi ** 2), places=12)
        self.assertAlmostEqual(
            float(values_by_name['catalan']), float(mpmath.catalan), places=12)


if __name__ == '__main__':
    unittest.main()
