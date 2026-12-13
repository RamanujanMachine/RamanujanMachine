"""
ESMA/modular_bm.py
==================

Fast, exact Berlekamp-Massey over the prime field ``F_p`` plus the multi-prime / CRT
machinery used by the ESMA exact-integer sieve (issue #34, items 2 and 4).

Motivation
----------
ESMA extracts a signed-regular-continued-fraction term sequence ``a_`` of (up to) ``depth``
terms and asks whether it satisfies a *short* integer linear recurrence.  The legacy code
extracts the whole sequence first and only then runs ``ESMA.massey.slow_massey`` on it.
Two questions can be answered much earlier and with a *provably sound* abort:

* if a term ``a_n`` is ``0`` the candidate is thrown away anyway (legacy behaviour);
* if the running linear complexity modulo any prime already exceeds a threshold, the
  candidate can never yield a short integer recurrence and extraction may stop.

The output convention is identical to :func:`ESMA.massey.slow_massey`: a coefficient list
``c`` with ``c[0] == 1``, lowest degree first, coefficients represented symmetrically in
``[-(p-1)/2, (p-1)/2]``, so that ``ESMA.enumerate_over_signed_rcf.
create_series_from_shift_reg`` consumes it unchanged.

Soundness of the early abort (proof)
------------------------------------
Let ``(s_n)`` be a sequence over ``Z`` satisfying an integer linear recurrence of order
``L``::

    s_n + c_1*s_{n-1} + ... + c_L*s_{n-L} = 0     for all n >= L.

Reducing that identity modulo a prime ``p`` gives the same linear relation for the reduced
sequence ``(s_n mod p)``; if ``c_L == 0 (mod p)`` the relation remains valid but has a
(smaller) effective order.  Therefore the linear complexity over ``F_p`` of the reduced
sequence satisfies ``L_p <= L``.

The Berlekamp-Massey linear complexity of a *prefix* is non-decreasing in the prefix
length and is bounded from above by the linear complexity of the whole sequence, i.e.
``L_p(prefix_k) <= L_p(whole) <= L`` for every ``k``.

Hence, for every prime ``p``::

    L_p(prefix) > threshold   ==>   no integer recurrence of order <= threshold exists.

Aborting such a candidate is exact - it is a *superset-preserving sieve*: it can never
drop a candidate whose true integer recurrence order is at most ``threshold``.
This is stated and property-tested in ``tests/test_esma_modular_bm.py``.

Multi-prime validation
----------------------
Running BM over several large primes and requiring all of them to yield the same linear
complexity ``L`` makes accidental agreement of a spurious recurrence astronomically
unlikely.  The coefficients are then reconstructed by CRT (symmetric range) and the
resulting integer recurrence is checked *exactly over Z* on the whole sequence
(:func:`verify_integer_recurrence`).  Only then is a recurrence accepted; this is a one
sided filter (it may drop nothing sound, but a dropped candidate is never a false hit).

Public API
----------
``class BerlekampMassey(prime)``        incremental/streaming BM over ``F_p``
``berlekamp_massey_mod(seq, prime)``    batch wrapper, same output as ``slow_massey``
``should_abort(length, threshold)``     sound early-abort predicate
``class MultiPrimeBerlekampMassey(primes)``  same input stream, one engine per prime
``multi_prime_complexities(seq, primes)``
``crt_reconstruct(residues, primes)``   signed CRT representative
``verify_integer_recurrence(seq, coeffs)``  exact integer check
``reconstruct_integer_recurrence(seq, primes, max_length)``  multi-prime + CRT + verify
"""

from math import prod

__all__ = [
    'BerlekampMassey',
    'MultiPrimeBerlekampMassey',
    'berlekamp_massey_mod',
    'should_abort',
    'multi_prime_complexities',
    'crt_reconstruct',
    'verify_integer_recurrence',
    'reconstruct_integer_recurrence',
]


def _inverse_mod(value, prime):
    """Multiplicative inverse of a non-zero ``value`` modulo a prime."""
    value %= prime
    if value == 0:
        raise ZeroDivisionError('no inverse of 0 modulo %d' % prime)
    return pow(value, prime - 2, prime) if prime > 2 else value


def _symmetric(value, prime):
    """Represent ``value`` in the symmetric range ``[-(p-1)/2, (p-1)/2]``."""
    return (value % prime + prime // 2) % prime - prime // 2


class BerlekampMassey(object):
    """
    Incremental Berlekamp-Massey over ``F_p``.

    Feed the terms one at a time with :meth:`update`; :attr:`length` is the current linear
    complexity (number of LFSR stages), :meth:`coefficients` returns the connection
    polynomial in the same convention as :func:`ESMA.massey.slow_massey`
    (``c[0] == 1``, lowest degree first, symmetric coefficient range).

    The implementation is a direct streaming reformulation of the classic BM algorithm::

        C(D) = 1 + c_1*D + ... + c_L*D^L,     s_n + sum_i c_i*s_{n-i} = 0

    It produces exactly the same polynomial as ``slow_massey`` on non-negative integer
    inputs (tested in ``tests/test_esma_modular_bm.py``).  Input terms may be arbitrary
    integers; they are reduced modulo ``p`` (the legacy ``slow_massey`` has a known quirk
    for negative input values that are exact multiples of ``p`` while the current
    complexity is 0; this implementation uses correct field arithmetic - see the tests).
    """

    __slots__ = ('prime', 'c', 'b', 'length', 'm', 'last_discrepancy', 'sequence', 'n')

    def __init__(self, prime):
        if not isinstance(prime, int) or prime < 2:
            raise ValueError('prime must be an integer >= 2')
        self.prime = prime
        self.c = [1]               # current connection polynomial, mod p, lowest first
        self.b = [1]               # connection polynomial at last length change
        self.length = 0            # current linear complexity L
        self.m = 1                 # steps since last length change
        self.last_discrepancy = 1  # discrepancy at last length change (mod p)
        self.sequence = []         # terms seen so far, residues in [0, p)
        self.n = 0                 # number of terms seen so far

    def update(self, term):
        """
        Feed one term.

        :param term: integer term of the sequence (reduced modulo the prime).
        :return: the current linear complexity (LFSR length) after the update.
        """
        p = self.prime
        residue = term % p
        self.sequence.append(residue)
        n = self.n
        self.n += 1
        c = self.c
        seq = self.sequence
        # discrepancy
        d = residue
        for i in range(1, self.length + 1):
            d += c[i] * seq[n - i]
        d %= p
        if d == 0:
            self.m += 1
            return self.length
        coef = (d * _inverse_mod(self.last_discrepancy, p)) % p
        old_c = c[:]  # B must receive the connection polynomial *before* the update
        if len(c) < self.m + len(self.b):
            c = c + [0] * (self.m + len(self.b) - len(c))
        b = self.b
        for i in range(len(b)):
            c[i + self.m] = (c[i + self.m] - coef * b[i]) % p
        self.c = c
        if 2 * self.length <= n:
            self.length = n + 1 - self.length
            self.b = old_c
            self.last_discrepancy = d
            self.m = 1
        else:
            self.m += 1
        return self.length

    def coefficients(self):
        """
        Return the current connection polynomial as a list of (symmetric) integers.

        The layout matches :func:`ESMA.massey.slow_massey` (and therefore
        ``create_series_from_shift_reg``) when ``slow_massey`` is given the same sequence:
        ``c[0] == 1``, lowest degree first.
        """
        p = self.prime
        first_non_zero = next((x for x in self.c if x != 0), 1)
        inv = _inverse_mod(first_non_zero, p)
        return [_symmetric((x * inv) % p, p) for x in self.c]


def berlekamp_massey_mod(seq, prime):
    """
    Batch Berlekamp-Massey over ``F_p``.

    :param seq: iterable of integers (reduced modulo ``prime``).
    :param prime: prime field size.
    :return: coefficient list in the ``slow_massey`` convention.
    """
    engine = BerlekampMassey(prime)
    for term in seq:
        engine.update(term)
    return engine.coefficients()


def should_abort(length, threshold):
    """
    Sound early-abort predicate.

    Returns ``True`` iff the current BM length exceeds ``threshold``.  As proved in the
    module docstring, a candidate for which this is true cannot satisfy an integer
    recurrence of order ``<= threshold``; aborting it never loses a result.
    """
    return length > threshold


class MultiPrimeBerlekampMassey(object):
    """
    Run one :class:`BerlekampMassey` engine per prime on the same input stream.

    :param primes: iterable of distinct primes.
    """

    __slots__ = ('primes', 'engines')

    def __init__(self, primes):
        self.primes = tuple(primes)
        if not self.primes:
            raise ValueError('at least one prime is required')
        self.engines = [BerlekampMassey(p) for p in self.primes]

    def update(self, term):
        """Feed one term to every prime engine; return the tuple of lengths."""
        return tuple(engine.update(term) for engine in self.engines)

    @property
    def lengths(self):
        """Current linear complexity per prime."""
        return tuple(engine.length for engine in self.engines)

    @property
    def max_length(self):
        """Largest current linear complexity over the primes."""
        return max(engine.length for engine in self.engines)

    def should_abort(self, threshold):
        """``True`` iff any prime's running BM length exceeds ``threshold``."""
        return any(should_abort(length, threshold) for length in self.lengths)

    def coefficients(self, index=0):
        """Coefficient list of engine ``index`` (default: first prime)."""
        return self.engines[index].coefficients()


def multi_prime_complexities(seq, primes):
    """
    Linear complexities of ``seq`` over each of ``primes``.

    :param seq: iterable of terms.
    :param primes: iterable of primes.
    :return: list of BM lengths, one per prime.
    """
    engines = [BerlekampMassey(p) for p in primes]
    for term in seq:
        for engine in engines:
            engine.update(term)
    return [engine.length for engine in engines]


def crt_reconstruct(residues, primes):
    """
    Chinese remainder reconstruction with a symmetric representative.

    :param residues: residues ``r_i`` (mod ``primes[i]``); integers of either sign.
    :param primes: pairwise coprime moduli (in ESMA: distinct primes).
    :return: the unique integer ``x`` congruent to every ``r_i`` modulo
             ``M = prod(primes)`` that lies in ``[-M/2, M/2)``.
    """
    if len(residues) != len(primes):
        raise ValueError('residues and primes must have the same length')
    if not primes:
        raise ValueError('at least one modulus is required')
    x = residues[0] % primes[0]
    modulus = primes[0]
    for r, p in zip(residues[1:], primes[1:]):
        diff = (r - x) % p
        inv = _inverse_mod(modulus % p, p)
        step = (diff * inv) % p
        x += modulus * step
        modulus *= p
    x %= modulus
    if x > modulus // 2:
        x -= modulus
    return x


def verify_integer_recurrence(seq, coeffs):
    """
    Exact integer verification of a linear recurrence on ``seq``.

    ``coeffs`` is a list ``[c_0, c_1, ..., c_L]`` with ``c_0 == 1`` (the
    ``slow_massey`` convention): the recurrence checked is
    ``sum_i coeffs[i] * seq[n-i] == 0`` for every ``n >= L``.

    :param seq: sequence of integers.
    :param coeffs: integer coefficient list, ``coeffs[0] == 1``.
    :return: ``True`` iff the recurrence holds exactly over Z on all available terms.
    """
    coeffs = list(coeffs)
    if not coeffs or coeffs[0] != 1:
        return False
    length = len(coeffs) - 1
    seq = list(seq)
    if len(seq) <= length:
        # no constraint can be checked; do not claim verification
        return False
    for n in range(length, len(seq)):
        total = 0
        for i in range(length + 1):
            total += coeffs[i] * seq[n - i]
        if total != 0:
            return False
    return True


def reconstruct_integer_recurrence(seq, primes, max_length):
    """
    Reconstruct a short integer recurrence from modular Berlekamp-Massey results.

    Procedure:

    1. run BM over every prime in ``primes``;
    2. require *all* primes to agree on the same linear complexity ``L`` and ``L <=
       max_length`` (otherwise return ``None``; reductions modulo a prime can only have a
       *smaller* complexity than the integer recurrence, so disagreement is an expected,
       harmless outcome of the sieve);
    3. CRT the ``L+1`` coefficients of the connection polynomial (symmetric range);
    4. verify the reconstructed recurrence exactly over Z on ``seq``.

    :param seq: sequence of integers.
    :param primes: iterable of distinct primes.
    :param max_length: maximal admissible recurrence order.
    :return: ``(coeffs, L)`` with ``coeffs[0] == 1`` and the recurrence verified exactly,
             or ``None``.
    """
    seq = list(seq)
    if not seq:
        return None
    polynomials = [berlekamp_massey_mod(seq, p) for p in primes]
    lengths = [len(poly) - 1 for poly in polynomials]
    if lengths and all(length == lengths[0] for length in lengths):
        length = lengths[0]
    else:
        return None
    if length > max_length:
        return None
    coeffs = []
    for i in range(length + 1):
        residues = [poly[i] if i < len(poly) else 0 for poly in polynomials]
        coeffs.append(crt_reconstruct(residues, list(primes)))
    if not verify_integer_recurrence(seq, coeffs):
        return None
    return coeffs, length
