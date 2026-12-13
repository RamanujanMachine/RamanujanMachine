"""
ESMA/mobius_orbit.py
====================

Möbius-symmetry tooling for rational LHS functions (issue #34, item 3).

Why this is **not** a search-space reduction
--------------------------------------------
Issue #34 proposed quotienting the ESMA LHS space by the action of Möbius transforms
``T(x) = (a*x+b)/(c*x+d)`` (integer ``a,b,c,d``, ``a*d-b*c != 0``), i.e. considering ``f``
and ``f∘T`` "the same" LHS.  For ESMA this is invalid:

* ESMA conjectures are identities about **one fixed constant** ``c`` (e.g. ``e``).  The LHS
  of the conjecture is the *number* ``f(c)``.  Under a transform the LHS becomes
  ``f(T(c))``, and for every non-identity Möbius transform ``T`` the number ``T(c)`` is
  different from ``c`` (``T(c) = c`` would make ``c`` algebraic of degree <= 2, which it is
  not for ``e, pi, Catalan, ...``).  So ``f∘T`` encodes a conjecture about a *different*
  number ``T(c)``; dropping ``f∘T`` silently drops conjectures about ``T(c)``.  A true
  identity for ``f(T(c))`` cannot be deduced from one for ``f(c)``.
* The only exact relation is between constants: an identity for ``f`` evaluated at ``c``
  maps to an identity for the *same* ``f`` evaluated at ``T(c)`` only after recomputing the
  signed RCF of ``T(c)``, i.e. after another search.

These facts are demonstrated numerically in ``tests/test_esma_canonical_lhs.py`` (class
``MobiusOrbitTests``; see also ``ESMA/docs/issue34_analysis.md``).

What the tooling *is* good for
------------------------------
* post-processing: grouping already-found results by LHS Möbius orbit (reporting only -
  :func:`classify_results_in_orbits` never filters results);
* re-running a search for another constant ``T(c)`` (a genuine, non-deduplicative use);
* sanity-checking LHS enumerations / transformations.

Conventions
-----------
``mobius_orbit(expression, ...)`` applies ``x -> (a*x+b)/(c*x+d)`` to the expression, i.e.
returns ``{f∘T}``.  Only integer matrices inside ``[-limit, limit]^4`` with non-zero
determinant (unless ``det_nonzero_only=False``) are used; a matrix proportional to another
one acts identically, so matrices are normalized (content 1, first non-zero entry positive)
before use.  Rational functions are compared **exactly** via primitive integer polynomial
pairs, so the orbit / representative computations are exact - no floating point.

Note that the set of transforms reachable in one step with a bounded window is *not* a
group orbit (compositions of two bounded transforms need not be bounded); the
representative returned by :func:`canonical_mobius_rep` is therefore deterministic for a
fixed ``(expression, limit)`` but may depend on ``limit``.  This is another manifestation of
the fact that the Möbius action cannot be quotiented out of the search.
"""

import itertools
from fractions import Fraction
from math import gcd

import sympy

__all__ = [
    'mobius_orbit',
    'canonical_mobius_rep',
    'classify_results_in_orbits',
    'apply_mobius',
    'same_mobius_orbit',
    'canonical_function_pair',
    'function_expression',
]


# ---------------------------------------------------------------------------
# exact rational function normalization (function up to a scalar, NOT up to sign)
# ---------------------------------------------------------------------------

def _as_symbol(symbol):
    if isinstance(symbol, str):
        return sympy.Symbol(symbol)
    return symbol


def _trim(poly):
    poly = list(poly)
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def _lcm(a, b):
    return a // gcd(a, b) * b


def _integer_coeffs(poly_expr, symbol):
    """Coefficient list (lowest first) of a sympy polynomial, as Fractions."""
    poly = sympy.Poly(poly_expr, symbol)
    if poly.degree() < 0:
        return None
    coeffs = []
    for c in reversed(poly.all_coeffs()):
        c = sympy.nsimplify(c)
        if c.is_Integer:
            coeffs.append(Fraction(int(c)))
        elif c.is_Rational:
            coeffs.append(Fraction(int(c.p), int(c.q)))
        else:
            raise ValueError('expression is not a rational function of %s: %s' % (symbol, poly_expr))
    return coeffs


def _normalize_function_pair(numer, denom):
    """
    Canonical pair of primitive integer polynomials for a rational function, up to a
    non-zero scalar factor (``f`` and ``-f`` are *different* functions here).

    Sign convention: the first non-zero coefficient of the numerator (highest degree
    first), and if the numerator is constant then of the denominator, is positive.
    """
    P = _trim([Fraction(c) for c in numer])
    Q = _trim([Fraction(c) for c in denom])
    if all(c == 0 for c in P) or all(c == 0 for c in Q):
        raise ValueError('zero numerator or denominator')
    den = 1
    for c in P + Q:
        den = _lcm(den, c.denominator)
    P = [int(c * den) for c in P]
    Q = [int(c * den) for c in Q]
    cont = 0
    for c in P + Q:
        cont = gcd(cont, abs(c))
    if cont > 1:
        P = [c // cont for c in P]
        Q = [c // cont for c in Q]
    sign = 1
    for c in reversed(P):
        if c != 0:
            sign = 1 if c > 0 else -1
            break
    else:
        for c in reversed(Q):
            if c != 0:
                sign = 1 if c > 0 else -1
                break
    if sign < 0:
        P = [-c for c in P]
        Q = [-c for c in Q]
    return (tuple(P), tuple(Q))


def canonical_function_pair(expression, symbol='x'):
    """
    Exact canonical key of a rational function: ``(numer_coeffs, denom_coeffs)``.

    The pair is invariant under multiplication of numerator and denominator by a common
    non-zero constant (the same function), but ``f`` and ``-f`` have different keys.

    :param expression: sympy expression, rational in ``symbol``.
    :param symbol: variable symbol (or its name).
    :return: ``(tuple_of_ints, tuple_of_ints)``.
    """
    symbol = _as_symbol(symbol)
    num, den = sympy.fraction(sympy.cancel(expression))
    P = _integer_coeffs(num, symbol)
    Q = _integer_coeffs(den, symbol)
    if P is None or Q is None:
        raise ValueError('constant expression has no rational-function representation')
    return _normalize_function_pair(P, Q)


def function_expression(pair, symbol='x'):
    """Build the sympy rational expression of a canonical pair."""
    symbol = _as_symbol(symbol)
    P, Q = pair
    numer = sum(c * symbol ** i for i, c in enumerate(P))
    denom = sum(c * symbol ** i for i, c in enumerate(Q))
    return numer / denom


def _pair_sort_key(pair):
    P, Q = pair
    return (max(max(abs(c) for c in P), max(abs(c) for c in Q)),
            len(P) - 1 + len(Q) - 1, len(P) - 1, len(Q) - 1, P, Q)


# ---------------------------------------------------------------------------
# Möbius action, implemented with exact integer polynomial arithmetic
# ---------------------------------------------------------------------------

def _poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _poly_pow(base, exponent):
    out = [1]
    for _ in range(exponent):
        out = _poly_mul(out, base)
    return out


def _poly_add(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return out


def _poly_scale(a, factor):
    return [c * factor for c in a]


def _homogeneous_evaluate(coeffs, s, t):
    """Evaluate ``sum_i coeffs[i] * s^i * t^(deg-i)`` (polynomials over Z)."""
    deg = len(coeffs) - 1
    total = [0]
    for i, c in enumerate(coeffs):
        if c == 0:
            continue
        term = _poly_mul(_poly_pow(s, i), _poly_pow(t, deg - i))
        total = _poly_add(total, _poly_scale(term, c))
    return _trim(total)


def _apply_to_pair(pair, a, b, c, d):
    """Canonical pair of ``f(T(x))`` where ``T(x) = (a*x+b)/(c*x+d)``."""
    P, Q = pair
    # T(x) as (s, t) with s = a*x+b, t = c*x+d  (lowest coefficient first)
    s = (b, a)
    t = (d, c)
    num = _homogeneous_evaluate(P, s, t)
    den = _homogeneous_evaluate(Q, s, t)
    deg_p = len(P) - 1
    deg_q = len(Q) - 1
    if deg_q > deg_p:
        num = _poly_mul(num, _poly_pow(t, deg_q - deg_p))
    elif deg_p > deg_q:
        den = _poly_mul(den, _poly_pow(t, deg_p - deg_q))
    return _normalize_function_pair(num, den)


def apply_mobius(expression, a, b, c, d, symbol='x'):
    """
    Return the exact expression of ``f((a*x+b)/(c*x+d))`` for a rational function ``f``.

    >>> import sympy
    >>> x = sympy.Symbol('x')
    >>> apply_mobius(1/x, 0, 1, 1, 0)  # 1/(1/x) == x
    x

    :param expression: rational sympy expression in ``symbol``.
    :param a: matrix entry.
    :param b: matrix entry.
    :param c: matrix entry.
    :param d: matrix entry.
    :param symbol: variable symbol (or its name).
    :return: sympy expression of the transformed function.
    """
    symbol = _as_symbol(symbol)
    if a * d - b * c == 0:
        raise ValueError('degenerate (non-invertible) Möbius matrix: ad - bc == 0')
    pair = canonical_function_pair(expression, symbol)
    return function_expression(_apply_to_pair(pair, int(a), int(b), int(c), int(d)), symbol)


def _normalized_matrices(limit):
    """Yield each distinct integer Möbius matrix acting on P^1(Q) once."""
    if limit < 0:
        raise ValueError('limit must be non-negative')
    seen = set()
    for a, b, c, d in itertools.product(range(-limit, limit + 1), repeat=4):
        if a * d - b * c == 0:
            continue
        content = gcd(gcd(abs(a), abs(b)), gcd(abs(c), abs(d)))
        if content == 0:
            continue
        a, b, c, d = a // content, b // content, c // content, d // content
        for entry in (a, b, c, d):
            if entry != 0:
                if entry < 0:
                    a, b, c, d = -a, -b, -c, -d
                break
        matrix = (a, b, c, d)
        if matrix not in seen:
            seen.add(matrix)
            yield matrix


def mobius_orbit(expression, symbol='x', limit=2, det_nonzero_only=True):
    """
    All distinct exact transforms ``f((a*x+b)/(c*x+d))`` for integer matrices with entries
    in ``[-limit, limit]``.

    Matrices proportional to each other act identically and are applied once.  The result
    is ordered deterministically by an exact canonical key (coefficient height, total
    degree, degrees, coefficients).

    :param expression: rational sympy expression in ``symbol``.
    :param symbol: variable symbol (or its name).
    :param limit: absolute bound for the matrix entries.
    :param det_nonzero_only: if False, keep singular matrices too (they are then skipped
                             because they do not define a Möbius transform).
    :return: list of sympy expressions.
    """
    symbol = _as_symbol(symbol)
    base = canonical_function_pair(expression, symbol)
    pairs = {}
    for a, b, c, d in _normalized_matrices(limit):
        if det_nonzero_only and a * d - b * c == 0:
            continue
        pairs.setdefault(_apply_to_pair(base, a, b, c, d), True)
    ordered = sorted(pairs, key=_pair_sort_key)
    return [function_expression(pair, symbol) for pair in ordered]


def canonical_mobius_rep(expression, symbol='x', limit=2):
    """
    Deterministic representative of the finite window Möbius orbit of ``expression``.

    It is the minimal element (by exact canonical key) of :func:`mobius_orbit` with the
    same ``limit``.  The representative is deterministic for a fixed ``(expression,
    limit)``; it is **not** a quotient-space representative, because the finite window
    orbit is not closed under composition and the Möbius action is not a valid
    search-space reduction for a fixed constant (see the module docstring).

    :param expression: rational sympy expression in ``symbol``.
    :param symbol: variable symbol (or its name).
    :param limit: absolute bound for the matrix entries.
    :return: sympy expression.
    """
    orbit = mobius_orbit(expression, symbol=symbol, limit=limit)
    if not orbit:
        raise ValueError('the window (%d) contains no invertible integer Möbius matrix' % limit)
    symbol = _as_symbol(symbol)
    return min(orbit, key=lambda e: _pair_sort_key(canonical_function_pair(e, symbol)))


def _orbit_pair_set(function_pair, limit):
    """Set of canonical pairs reachable from ``function_pair`` in one bounded window."""
    return {_apply_to_pair(function_pair, a, b, c, d)
            for a, b, c, d in _normalized_matrices(limit)}


def same_mobius_orbit(expression1, expression2, symbol='x', limit=2):
    """
    Exact (within the finite window) Möbius-equivalence test for two rational functions.

    Returns ``True`` if one function is ``f`` and the other ``f∘T`` for an integer Möbius
    matrix with entries in ``[-limit, limit]`` (in either direction).  This is a *reporting*
    predicate only: ESMA must not use it to drop LHS candidates, because Möbius-equivalent
    LHS functions are conjectures about different constants (see the module docstring).
    """
    symbol = _as_symbol(symbol)
    pair1 = canonical_function_pair(expression1, symbol)
    pair2 = canonical_function_pair(expression2, symbol)
    if pair1 == pair2:
        return True
    if pair2 in _orbit_pair_set(pair1, limit):
        return True
    return pair1 in _orbit_pair_set(pair2, limit)


# ---------------------------------------------------------------------------
# post-search reporting
# ---------------------------------------------------------------------------

def _strip_abs(expression):
    """Remove ``Abs`` wrappers (the search identifies f with -f, and |f| is not rational)."""
    return expression.replace(sympy.Abs, lambda arg: arg)


def _to_generic_function(expression, symbol):
    """
    Convert a LHS expression containing a fixed constant (``E``, ``pi``, ``Catalan``, ...)
    into the rational function of ``symbol`` it came from.

    ``exp(k*1)`` atoms produced by sympy's automatic evaluation of ``E**k`` are rewritten
    to ``symbol**k``; hyperbolics/trig of rational arguments are first rewritten to
    exponentials.  All remaining non-rational numeric atoms (number symbols such as ``E``,
    ``pi``, ``Catalan``) are replaced by ``symbol``.
    """
    expression = _strip_abs(expression)
    expression = expression.rewrite(sympy.exp)
    expression = sympy.expand(expression)

    def is_exp_atom(atom):
        return (isinstance(atom, sympy.exp) and atom.args and atom.args[0].is_number
                and atom is not sympy.E)

    def exp_to_power(atom):
        exponent = atom.args[0]
        if exponent.is_Integer:
            return symbol ** int(exponent)
        if exponent.is_Rational:
            return symbol ** (int(exponent.p) / int(exponent.q))
        raise ValueError('cannot convert exp(%s) to a rational power of %s' % (exponent, symbol))

    expression = expression.replace(is_exp_atom, exp_to_power)
    expression = expression.replace(lambda atom: atom is sympy.E, lambda atom: symbol)
    expression = expression.replace(
        lambda atom: atom.is_number and not atom.is_rational and not isinstance(atom, sympy.exp)
        and atom is not sympy.E,
        lambda atom: symbol)
    return sympy.cancel(expression)


def classify_results_in_orbits(results, symbol='x', limit=2):
    """
    Group ``find_hits()`` results by the Möbius orbit of their LHS (report only!).

    Each result is a ``[lhs, sign_period, a_initialization, lfsr]`` list as returned by
    ``SignedRcfEnumeration.find_hits``.  Results whose LHS expressions are Möbius-equivalent
    (as rational functions of the search constant) end up in the same group.  This function
    **never filters or modifies** results - it is a post-processing report.

    Grouping is done with a union-find over the *symmetric* finite-window relation
    (:func:`same_mobius_orbit`), so results that are related in either direction are merged
    even if the minimal representative of one of them is not reachable from the other within
    the window.  The relation is still window-bounded; in particular, for
    ``poly_deg=1`` every LHS is a Möbius transformation of every other, so a single group
    would be reported - which is precisely why quotienting the search space by Möbius
    symmetry is invalid for a fixed constant (it would merge conjectures about different
    numbers).

    Because ESMA's LHS expressions are evaluated at one fixed constant, the original
    function of the search variable is recovered by replacing the constant atoms with
    ``symbol`` (see :func:`_to_generic_function`).  This is a reporting heuristic: for a
    single search all LHS expressions share the same constant, which is the intended use.

    :param results: list of result tuples as returned by ``find_hits()``.
    :param symbol: dummy variable used to compare LHS functions.
    :param limit: matrix entry bound for the finite window relation.
    :return: dict mapping a representative LHS expression of each group to the list of
             result indices belonging to that group.
    """
    symbol = _as_symbol(symbol)
    pairs = [canonical_function_pair(_to_generic_function(result[0], symbol), symbol)
             for result in results]
    orbit_sets = [_orbit_pair_set(pair, limit) for pair in pairs]
    parent = list(range(len(pairs)))

    def find(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left, right):
        root_left, root_right = find(left), find(right)
        if root_left != root_right:
            parent[root_right] = root_left

    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            if pairs[i] == pairs[j] or pairs[j] in orbit_sets[i] or pairs[i] in orbit_sets[j]:
                union(i, j)

    components = {}
    for index in range(len(pairs)):
        components.setdefault(find(index), []).append(index)

    groups = []
    for indices in components.values():
        component_pairs = {pairs[index] for index in indices}
        for index in indices:
            component_pairs |= orbit_sets[index]
        rep_pair = min(component_pairs, key=_pair_sort_key)
        groups.append((_pair_sort_key(rep_pair), function_expression(rep_pair, symbol), indices))
    groups.sort(key=lambda item: item[0])
    return {rep: sorted(indices) for _, rep, indices in groups}
