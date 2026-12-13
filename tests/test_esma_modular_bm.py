"""
Tests for ``ESMA/modular_bm.py`` - exact modular Berlekamp-Massey, sound early abort,
multi-prime sieve and CRT validation (issue #34).

Run from the worktree root::

    python -m unittest tests.test_esma_modular_bm -v
"""

import os
import random
import sys
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ESMA_DIR = os.path.join(REPO_ROOT, 'ESMA')
for path in (REPO_ROOT, ESMA_DIR):
    if path not in sys.path:
        sys.path.insert(0, path)

from massey import slow_massey  # noqa: E402  (legacy reference implementation)

import modular_bm  # noqa: E402


BIG_PRIMES = (199, 1000000007, 1000000009)
MIXED_PRIMES = (2, 3, 5, 7, 199, 1000000007)


def clear_end_zeros(items):
    while items and items[-1] == 0:
        items.pop()
    return items


def generate_recurrence(coeffs, length, seed=0):
    """Generate an integer sequence satisfying ``a_n + sum coeffs[i] a_{n-i} = 0``."""
    rng = random.Random(seed)
    order = len(coeffs) - 1
    seq = [rng.randrange(-50, 51) for _ in range(order)]
    for n in range(order, length):
        total = 0
        for i in range(1, order + 1):
            total += coeffs[i] * seq[n - i]
        seq.append(-total)
    return seq


class SlowMasseyEquivalenceTests(unittest.TestCase):
    """The new BM must reproduce the legacy ``slow_massey`` output exactly."""

    def assert_same(self, seq, prime):
        reference = list(slow_massey(seq, prime))
        result = modular_bm.berlekamp_massey_mod(seq, prime)
        self.assertEqual(reference, result,
                         msg='BM mismatch for prime %d on seq=%r' % (prime, seq))

    def test_fibonacci_type(self):
        for prime in BIG_PRIMES:
            seq = [0, 1]
            for _ in range(40):
                seq.append((seq[-1] + seq[-2]) % prime)
            self.assert_same(seq, prime)

    def test_constant(self):
        for prime in BIG_PRIMES:
            for value in (0, 1, 7, prime - 1):
                self.assert_same([value] * 25, prime)

    def test_polynomial_mod_p(self):
        for prime in BIG_PRIMES:
            seq = [(3 * n * n + 2 * n + 1) % prime for n in range(40)]
            self.assert_same(seq, prime)

    def test_random_sequences(self):
        rng = random.Random(1234)
        for prime in BIG_PRIMES:
            for _ in range(10):
                seq = [rng.randrange(prime) for _ in range(rng.randrange(0, 40))]
                self.assert_same(seq, prime)

    def test_negative_terms(self):
        # ESMA term sequences contain negative integers; the modular BM uses correct
        # field arithmetic (unlike the legacy negative-multiple-of-p quirk).
        rng = random.Random(4321)
        for prime in BIG_PRIMES:
            for _ in range(10):
                seq = [rng.randrange(-10 ** 6, 10 ** 6) for _ in range(30)]
                if any(x < 0 and x % prime == 0 for x in seq):
                    continue  # legacy quirk territory - not compared
                self.assert_same(seq, prime)

    def test_empty_and_short(self):
        for prime in BIG_PRIMES:
            self.assertEqual(list(slow_massey([], prime)),
                             modular_bm.berlekamp_massey_mod([], prime))
            self.assertEqual(list(slow_massey([5], prime)),
                             modular_bm.berlekamp_massey_mod([5], prime))
            self.assertEqual(list(slow_massey([0, 0, 0], prime)),
                             modular_bm.berlekamp_massey_mod([0, 0, 0], prime))


class IncrementalTests(unittest.TestCase):
    """Streaming BM must equal batch BM at every prefix."""

    def test_incremental_equals_batch(self):
        rng = random.Random(99)
        cases = []
        for prime in BIG_PRIMES:
            cases.append((prime, [rng.randrange(prime) for _ in range(30)]))
            seq = [rng.randrange(prime), rng.randrange(prime)]
            for _ in range(25):
                seq.append((seq[-1] + seq[-2]) % prime)
            cases.append((prime, seq))
        for prime, seq in cases:
            engine = modular_bm.BerlekampMassey(prime)
            for n, term in enumerate(seq):
                length = engine.update(term)
                self.assertEqual(length, engine.length)
                self.assertEqual(engine.coefficients(),
                                 modular_bm.berlekamp_massey_mod(seq[:n + 1], prime))

    def test_length_is_non_decreasing(self):
        rng = random.Random(7)
        for prime in BIG_PRIMES:
            seq = [rng.randrange(prime) for _ in range(40)]
            engine = modular_bm.BerlekampMassey(prime)
            previous = 0
            for term in seq:
                length = engine.update(term)
                self.assertGreaterEqual(length, previous)
                previous = length

    def test_coefficient_convention(self):
        rng = random.Random(8)
        for prime in BIG_PRIMES:
            seq = [rng.randrange(prime) for _ in range(30)]
            coeffs = modular_bm.berlekamp_massey_mod(seq, prime)
            self.assertEqual(coeffs[0], 1)
            half = prime // 2
            for coefficient in coeffs:
                self.assertGreaterEqual(coefficient, -half)
                self.assertLessEqual(coefficient, half)
            # coefficients really annihilate the sequence over F_p
            length = len(clear_end_zeros(coeffs[:])) - 1
            for n in range(length, len(seq)):
                total = sum(coeffs[i] * seq[n - i] for i in range(length + 1)) % prime
                self.assertEqual(total, 0)


class EarlyAbortTests(unittest.TestCase):
    """The early-abort criterion must be sound (superset preserving)."""

    def test_should_abort_threshold(self):
        self.assertFalse(modular_bm.should_abort(5, 5))
        self.assertTrue(modular_bm.should_abort(6, 5))
        self.assertFalse(modular_bm.should_abort(0, 0))
        self.assertTrue(modular_bm.should_abort(1, 0))

    def test_no_false_negative_random_recurrences(self):
        rng = random.Random(31337)
        for trial in range(120):
            order = rng.randrange(1, 8)
            coeffs = [1] + [rng.randrange(-20, 21) for _ in range(order)]
            primes = (rng.choice(MIXED_PRIMES), rng.choice(BIG_PRIMES))
            seq = generate_recurrence(coeffs, 80, seed=trial)
            engine = modular_bm.MultiPrimeBerlekampMassey(primes)
            for n, term in enumerate(seq):
                lengths = engine.update(term)
                # reducing the integer recurrence mod p can only lower the order
                self.assertTrue(all(length <= order for length in lengths),
                                msg='modular complexity %r exceeds integer order %d (prime %r)'
                                    % (lengths, order, primes))
                self.assertFalse(engine.should_abort(order),
                                 msg='false abort at term %d: lengths=%r, order=%d' % (n, lengths, order))

    def test_abort_happens_for_unstructured_sequence(self):
        rng = random.Random(555)
        seq = [rng.randrange(1000000007) for _ in range(200)]
        engine = modular_bm.MultiPrimeBerlekampMassey((1000000007,))
        aborted_at = None
        for n, term in enumerate(seq):
            engine.update(term)
            if engine.should_abort(10):
                aborted_at = n
                break
        self.assertIsNotNone(aborted_at)
        self.assertLess(aborted_at, 60)

    def test_multi_prime_never_aborts_structured_sequence(self):
        """The multi-prime early-abort filter preserves every true short recurrence."""
        rng = random.Random(2024)
        for trial in range(60):
            order = rng.randrange(1, 6)
            coeffs = [1] + [rng.randrange(-9, 10) for _ in range(order)]
            seq = generate_recurrence(coeffs, 60, seed=trial)
            threshold = order  # any order <= threshold must survive
            engine = modular_bm.MultiPrimeBerlekampMassey(BIG_PRIMES)
            dropped = False
            for term in seq:
                engine.update(term)
                if engine.should_abort(threshold):
                    dropped = True
                    break
            self.assertFalse(dropped, msg='dropped a genuine recurrence of order %d' % order)


class MultiPrimeTests(unittest.TestCase):

    def test_streaming_matches_batch_lengths(self):
        rng = random.Random(18)
        seq = [rng.randrange(1000000007) for _ in range(35)]
        engine = modular_bm.MultiPrimeBerlekampMassey(BIG_PRIMES)
        for term in seq:
            engine.update(term)
        expected = [len(modular_bm.berlekamp_massey_mod(seq, p)) - 1 for p in BIG_PRIMES]
        self.assertEqual(list(engine.lengths), expected)
        self.assertEqual(engine.max_length, max(expected))
        self.assertEqual(modular_bm.multi_prime_complexities(seq, BIG_PRIMES), expected)
        self.assertEqual(engine.coefficients(0),
                         modular_bm.berlekamp_massey_mod(seq, BIG_PRIMES[0]))


class CrtTests(unittest.TestCase):

    def test_signed_reconstruction(self):
        primes = [101, 103, 107]
        modulus = 101 * 103 * 107
        for value in (-modulus // 2 + 1, -1000, -1, 0, 1, 42, modulus // 2 - 1):
            residues = [value % p for p in primes]
            self.assertEqual(modular_bm.crt_reconstruct(residues, primes), value)

    def test_symmetric_representative(self):
        primes = [7, 11]
        modulus = 77
        # x == -1 mod 77 must come back as -1, not 76
        self.assertEqual(modular_bm.crt_reconstruct([6, 10], primes), -1)
        for value in range(-(modulus // 2), modulus // 2):
            self.assertEqual(modular_bm.crt_reconstruct([value % p for p in primes], primes), value)

    def test_length_mismatch_raises(self):
        with self.assertRaises(ValueError):
            modular_bm.crt_reconstruct([1, 2], [3])
        with self.assertRaises(ValueError):
            modular_bm.crt_reconstruct([], [])


class IntegerRecurrenceTests(unittest.TestCase):

    def test_verify_recurrence(self):
        seq = generate_recurrence([1, -3, 2], 30, seed=1)
        self.assertTrue(modular_bm.verify_integer_recurrence(seq, [1, -3, 2]))
        self.assertFalse(modular_bm.verify_integer_recurrence(seq, [1, -3, 3]))
        self.assertFalse(modular_bm.verify_integer_recurrence(seq, [-1, -3, 2]))
        self.assertFalse(modular_bm.verify_integer_recurrence(seq, [1]))
        self.assertFalse(modular_bm.verify_integer_recurrence([1, 2], [1, -3, 2]))

    def test_reconstruct_random_recurrences(self):
        rng = random.Random(909)
        for trial in range(25):
            order = rng.randrange(1, 6)
            coeffs = [1] + [rng.randrange(-9, 10) for _ in range(order)]
            seq = generate_recurrence(coeffs, 60, seed=trial)
            result = modular_bm.reconstruct_integer_recurrence(seq, BIG_PRIMES, max_length=6)
            self.assertIsNotNone(result)
            recovered, length = result
            self.assertEqual(length, order)
            self.assertEqual(recovered, coeffs)

    def test_reconstruct_respects_max_length(self):
        coeffs = [1, -3, 2, 5]
        seq = generate_recurrence(coeffs, 40, seed=3)
        self.assertIsNone(modular_bm.reconstruct_integer_recurrence(seq, BIG_PRIMES, max_length=2))
        result = modular_bm.reconstruct_integer_recurrence(seq, BIG_PRIMES, max_length=3)
        self.assertEqual(result, (coeffs, 3))

    def test_reconstruct_rejects_disagreeing_primes(self):
        # a_n = a_{n-1} + 7*a_{n-2} with a_0 = 8, a_1 = 1: modulo 7 the sequence is the
        # constant sequence 1 (order 1), while over Z the order is 2.  Primes therefore
        # disagree and reconstruction must (soundly) give up rather than guess.
        coeffs = [1, -1, -7]
        seq = [8, 1]
        for n in range(2, 40):
            seq.append(seq[n - 1] + 7 * seq[n - 2])
        mod7 = [value % 7 for value in seq]
        self.assertEqual(len(modular_bm.berlekamp_massey_mod(mod7, 7)) - 1, 1)
        self.assertIsNone(modular_bm.reconstruct_integer_recurrence(seq, (7, 1000000007), max_length=2))
        # with primes that do not divide the leading coefficient it succeeds
        self.assertEqual(modular_bm.reconstruct_integer_recurrence(seq, BIG_PRIMES, max_length=2),
                         (coeffs, 2))

    def test_reconstruction_verifies_exactly(self):
        """CRT coefficients are only accepted after exact verification over Z."""
        # a sequence which is *not* produced by any short integer recurrence cannot be
        # reconstructed (the CRT representative will fail verification).
        rng = random.Random(64)
        seq = [rng.randrange(-10 ** 9, 10 ** 9) for _ in range(40)]
        self.assertIsNone(modular_bm.reconstruct_integer_recurrence(seq, BIG_PRIMES, max_length=6))


class SeriesRoundTripTests(unittest.TestCase):
    """BM must recover the LFSR that generated a sequence (ESMA usage)."""

    @staticmethod
    def create_series(poly, initials, n):
        series = list(initials)
        for i in range(len(series), n):
            value = 0
            for j in range(1, len(poly)):
                value -= poly[j] * series[i - j]
            series.append(value)
        return series

    def test_round_trip(self):
        rng = random.Random(2718)
        for prime in BIG_PRIMES:
            for order in range(1, 6):
                for _ in range(3):
                    poly = [1] + [rng.randrange(-5, 6) for _ in range(order)]
                    initials = [rng.randrange(-20, 21) for _ in range(order)]
                    series = self.create_series(poly, initials, 60)
                    coeffs = clear_end_zeros(modular_bm.berlekamp_massey_mod(series, prime))
                    self.assertEqual(coeffs, clear_end_zeros(poly[:]))
                    self.assertTrue(modular_bm.verify_integer_recurrence(series, poly))


if __name__ == '__main__':
    unittest.main()
