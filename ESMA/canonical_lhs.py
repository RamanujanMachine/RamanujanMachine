"""
ESMA/canonical_lhs.py
=====================

Stern-Brocot style, *exact integer* enumeration of canonical rational LHS functions
(issue #34, item 1).

The legacy ESMA LHS enumeration (:meth:`ESMA.enumerate_over_signed_rcf.SignedRcfEnumeration.
create_rational_variations_enum`) iterates over the raw coefficient box
``(2*coeff_lim+1)^(2*(poly_deg+1))`` and calls ``sympy.simplify`` on every single
candidate pair, then keeps ``abs(simplified fraction)`` in a set.  ``sympy.simplify`` is
both very slow (~10 ms per candidate here) and *not a canonical form*: it may return
structurally different expressions for the very same rational function (e.g. both
``1/(2+2*x)`` and ``1/(2*(1+x))`` are returned for the same LHS).  The legacy output set
therefore contains a handful of duplicate LHS values (2 for ``poly_deg=1, coeff_lim=2``,
8 for ``poly_deg=1, coeff_lim=3``, 3 for ``poly_deg=2, coeff_lim=1``); those duplicates
are searched twice.

This module replaces that procedure with exact integer/rational arithmetic:

* every rational function ``P(x)/Q(x)`` is mapped to a **canonical pair** of primitive
  integer coefficient tuples (see :func:`canonicalize_pair`), so each *distinct* LHS is
  produced exactly once and no symbolic simplification is needed in the hot loop;
* canonical pairs are emitted in **breadth-first order of increasing coefficient height**
  ``h = max |coefficient|`` (the Stern-Brocot analogue: cheap/simple functions first);
* sympy objects are built only once per unique canonical pair.

Equivalence used
----------------
The search stores ``abs(f)`` (the legacy code adds ``abs(sympy.simplify(f))`` to a set),
so ``f`` and ``-f`` are the same search candidate.  Canonicalization therefore identifies
``(P, Q)`` with ``(-P, -Q)`` (same function) **and** with ``(-P, Q)`` (negated function);
equivalently each of ``P`` and ``Q`` is normalized independently to have a positive
leading coefficient (the leading coefficient of a constant polynomial is the constant).
The sign of the ratio itself is *not* forced - the expressions returned by
:func:`create_canonical_lhs_enumeration` are wrapped in ``Abs`` exactly like the legacy
ones.

``min_degree`` bug fix
----------------------
The legacy filter ``if len(numer) >= self.min_deg + 1`` can never be false (all raw
coefficient tuples have length ``poly_deg+1``), so ``min_deg`` is ignored by the legacy
code path.  Here the *actual polynomial degrees* (highest nonzero coefficient) of numerator
**and** denominator must be at least ``min_degree``.  The legacy code path is left
untouched (historic behaviour, documented as buggy in the class docstring of
``SignedRcfEnumeration``).

Public API
----------
``canonicalize_pair(numerator, denominator, min_degree=0)``
    Map one raw integer coefficient pair to its canonical pair (or ``None``).
``iter_canonical_pairs(max_degree, coeff_limit, min_degree=0)``
    Yield canonical ``(numer, denom)`` integer tuples in BFS order (generator).
``canonical_pairs(max_degree, coeff_limit, min_degree=0)``
    Materialized list of the above.
``create_canonical_lhs_enumeration(max_degree, coeff_limit, min_degree=0, symbol=None)``
    Set of sympy expressions ``Abs(numer(symbol)/denom(symbol))`` - same return shape as
    the legacy enumeration.
"""

import itertools
from fractions import Fraction
from math import gcd

import sympy

__all__ = [
    'canonicalize_pair',
    'iter_canonical_pairs',
    'canonical_pairs',
    'create_canonical_lhs_enumeration',
    'pair_degree',
    'pair_height',
]


# ---------------------------------------------------------------------------
# small exact polynomial helpers (pure python, no sympy in the hot loop)
# ---------------------------------------------------------------------------

def _trim(poly):
    """Drop redundant trailing zero coefficients (list is lowest-degree first)."""
    poly = list(poly)
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def _is_zero(poly):
    return all(c == 0 for c in poly)


def _lcm(a, b):
    return a // gcd(a, b) * b


def _poly_mod(a, b):
    """Remainder of a / b over Q.  Both are integer/Fraction lists, lowest first."""
    a = [Fraction(c) for c in _trim(a)]
    b = [Fraction(c) for c in _trim(b)]
    db = len(b) - 1
    lb = b[-1]
    while len(a) - 1 >= db and not _is_zero(a):
        shift = len(a) - 1 - db
        factor = a[-1] / lb
        for i in range(db + 1):
            a[i + shift] -= factor * b[i]
        a = _trim(a)
    return a


def _poly_div_exact(a, b):
    """Quotient a / b over Q (assumes divisibility).  Lowest-degree first."""
    a = [Fraction(c) for c in _trim(a)]
    b = [Fraction(c) for c in _trim(b)]
    db = len(b) - 1
    lb = b[-1]
    q = [Fraction(0)] * max(len(a) - db, 1)
    while len(a) - 1 >= db and not _is_zero(a):
        shift = len(a) - 1 - db
        factor = a[-1] / lb
        if len(q) < shift + 1:
            q += [Fraction(0)] * (shift + 1 - len(q))
        q[shift] = factor
        for i in range(db + 1):
            a[i + shift] -= factor * b[i]
        a = _trim(a)
    return _trim(q)


def _monic_gcd(a, b):
    """Monic polynomial gcd over Q (Euclid).  Returns ``[Fraction(1)]`` when coprime."""
    a = [Fraction(c) for c in _trim(a)]
    b = [Fraction(c) for c in _trim(b)]
    while not _is_zero(b):
        a, b = b, _poly_mod(a, b)
    if _is_zero(a):
        return [Fraction(1)]
    lead = a[-1]
    return [c / lead for c in a]


def _poly_gcd(a, b):
    """
    Polynomial gcd of two polynomials with integer coefficients, up to a constant.

    Returns ``None`` when the gcd is trivial (constant), otherwise a *primitive* integer
    coefficient list (content 1) for the gcd polynomial.  Fast integer paths are used for
    the degree-1 cases, which dominate the enumeration.
    """
    A, B = _trim(a), _trim(b)
    if len(A) == 1 or len(B) == 1:
        return None  # a non-zero constant is coprime with everything non-constant
    # both non-constant
    if len(A) == 2 and len(B) == 2:
        # two linear polynomials: common root iff the "cross" determinant vanishes
        if A[1] * B[0] - A[0] * B[1] == 0:
            return _primitive(_monic_gcd(A, B))
        return None
    if len(A) == 2 or len(B) == 2:
        # one linear poly P(x)=p1*x+p0, the other Q.  P | Q  <=>  p1^deg(Q) * Q(-p0/p1) == 0
        P, Q = (A, B) if len(A) == 2 else (B, A)
        p1, p0 = P[1], P[0]
        d = len(Q) - 1
        # evaluate p1^d * Q(-p0/p1) with integer arithmetic
        value = 0
        for i, q in enumerate(Q):
            value += q * ((-p0) ** i) * (p1 ** (d - i))
        if value == 0:
            return _primitive(_monic_gcd(P, Q))
        return None
    g = _monic_gcd(A, B)
    if len(_trim(g)) == 1:
        return None
    return _primitive(g)


def _primitive(poly):
    """Make a rational coefficient polynomial integer, primitive (content 1)."""
    poly = _trim(poly)
    den = 1
    for c in poly:
        den = _lcm(den, Fraction(c).denominator)
    ints = [int(Fraction(c) * den) for c in poly]
    cont = 0
    for c in ints:
        cont = gcd(cont, abs(c))
    if cont > 1:
        ints = [c // cont for c in ints]
    return ints


# ---------------------------------------------------------------------------
# canonical form
# ---------------------------------------------------------------------------

def canonicalize_pair(numerator, denominator, min_degree=0):
    """
    Canonicalize one raw integer coefficient pair ``(numerator, denominator)``.

    Steps (exact integer/rational arithmetic, no sympy):

    1. drop redundant trailing zero coefficients (track actual degrees);
    2. divide out the polynomial gcd over Q (monic, Euclid);
    3. clear denominators and divide by the positive integer content of *all* coefficients;
    4. normalize signs *independently* on numerator and denominator, so that each has a
       positive leading coefficient (this identifies ``f`` with ``-f``, matching the
       ``abs()`` of the legacy enumeration);
    5. enforce the ``min_degree`` filter on the *actual* degrees of numerator and
       denominator.

    :param numerator: integer coefficients, index = exponent (index 0 = free coefficient).
    :param denominator: integer coefficients, index = exponent.
    :param min_degree: minimal actual (not nominal) degree of both numerator and denominator.
    :return: ``(numer_tuple, denom_tuple)`` of ints, or ``None`` when the pair is invalid:
             a zero polynomial, a constant ratio (``deg numer = deg denom = 0``), or it
             violates ``min_degree``.
    """
    P = _trim(numerator)
    Q = _trim(denominator)
    if _is_zero(P) or _is_zero(Q):
        return None
    if min_degree < 0:
        raise ValueError('min_degree must be non-negative')
    if len(P) == 1 and len(Q) == 1:
        return None  # constant LHS - not a function of the constant
    G = _poly_gcd(P, Q)
    if G is not None:
        Pf = _poly_div_exact(P, G)
        Qf = _poly_div_exact(Q, G)
    else:
        Pf, Qf = [Fraction(c) for c in P], [Fraction(c) for c in Q]
    Pf, Qf = _trim(Pf), _trim(Qf)
    if len(Pf) == 1 and len(Qf) == 1:
        return None  # ratio reduced to a constant
    # clear denominators, then divide by the joint content
    den = 1
    for c in Pf + Qf:
        den = _lcm(den, c.denominator)
    Pz = [int(c * den) for c in Pf]
    Qz = [int(c * den) for c in Qf]
    cont = 0
    for c in Pz + Qz:
        cont = gcd(cont, abs(c))
    if cont != 1:
        Pz = [c // cont for c in Pz]
        Qz = [c // cont for c in Qz]
    Pz, Qz = _trim(Pz), _trim(Qz)
    # independent sign normalization (f ~ -f under abs())
    if Pz[-1] < 0:
        Pz = [-c for c in Pz]
    if Qz[-1] < 0:
        Qz = [-c for c in Qz]
    if len(Pz) - 1 < min_degree or len(Qz) - 1 < min_degree:
        return None
    return (tuple(Pz), tuple(Qz))


def pair_degree(pair):
    """``(deg numer, deg denom)`` of a canonical pair (actual degrees)."""
    numer, denom = pair
    return len(numer) - 1, len(denom) - 1


def pair_height(pair):
    """Coefficient height ``max |coefficient|`` of a canonical pair."""
    numer, denom = pair
    return max(max(abs(c) for c in numer), max(abs(c) for c in denom))


# ---------------------------------------------------------------------------
# breadth-first (Stern-Brocot style) enumeration
# ---------------------------------------------------------------------------

def _pair_sort_key(pair):
    """Deterministic total order inside one height level."""
    dn, dd = pair_degree(pair)
    return (dn, dd, pair[0], pair[1])


def iter_canonical_pairs(max_degree, coeff_limit, min_degree=0):
    """
    Yield every canonical rational LHS pair exactly once, breadth-first in the
    coefficient height ``h = max |coefficient|``, ``h = 1, 2, ..., coeff_limit``.

    Within one height the order is by (numerator degree, denominator degree, coefficient
    tuples).  Note that the canonical representative of any raw pair whose coefficients
    live in ``[-coeff_limit, coeff_limit]`` also lives in that box: dividing by a
    polynomial gcd / content can only lower coefficient heights, and the canonical
    representative of a raw pair is itself a raw pair of the box.  Hence a full scan of
    the raw box finds every canonical pair.

    :param max_degree: maximal degree of numerator and denominator.
    :param coeff_limit: maximal absolute value of any coefficient.
    :param min_degree: minimal *actual* degree of both numerator and denominator.
    :return: generator of ``(numer, denom)`` tuples of ints.
    """
    if max_degree < 0:
        raise ValueError('max_degree must be non-negative')
    if coeff_limit < 1:
        return
    n_coeffs = 2 * (max_degree + 1)
    seen = set()
    for height in range(1, coeff_limit + 1):
        new_pairs = []
        for raw in itertools.product(range(-height, height + 1), repeat=n_coeffs):
            pair = canonicalize_pair(raw[:max_degree + 1], raw[max_degree + 1:],
                                     min_degree=min_degree)
            if pair is not None and pair not in seen:
                seen.add(pair)
                new_pairs.append(pair)
        # new pairs found while scanning the box of height `height` have canonical height
        # exactly `height` (anything smaller was already found by a previous scan)
        new_pairs.sort(key=_pair_sort_key)
        for pair in new_pairs:
            yield pair


def canonical_pairs(max_degree, coeff_limit, min_degree=0):
    """List version of :func:`iter_canonical_pairs`."""
    return list(iter_canonical_pairs(max_degree, coeff_limit, min_degree=min_degree))


def _build_polynomial(coefficients, symbol):
    """Build a sympy polynomial from integer coefficients (index = exponent)."""
    value = 0
    for i, c in enumerate(coefficients):
        value += c * symbol ** i
    return value


def create_canonical_lhs_enumeration(max_degree, coeff_limit, min_degree=0, symbol=None):
    """
    Build the set of all canonical LHS expressions ``Abs(numer(symbol)/denom(symbol))``.

    The expressions are built exactly once per unique canonical pair (no symbolic
    simplification is used), which makes this strictly faster than the legacy
    ``sympy.simplify`` based enumeration while producing the same set of rational
    functions.

    :param max_degree: maximal degree of numerator and denominator.
    :param coeff_limit: maximal absolute value of any coefficient.
    :param min_degree: minimal actual degree of numerator and denominator (bug-fixed,
                       unlike the legacy ``min_deg``).
    :param symbol: sympy expression to substitute for the variable.  ``None`` (default)
                   uses the plain symbol ``x`` (the generic "build" mode).
    :return: set of sympy expressions of the form ``Abs(P(symbol)/Q(symbol))``.
    """
    if symbol is None:
        symbol = sympy.Symbol('x')
    expressions = set()
    for numer, denom in iter_canonical_pairs(max_degree, coeff_limit, min_degree=min_degree):
        numer_sym = _build_polynomial(numer, symbol)
        denom_sym = _build_polynomial(denom, symbol)
        expressions.add(sympy.Abs(numer_sym / denom_sym))
    return expressions
