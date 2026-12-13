"""2x2 polynomial matrices used to represent conservative matrix fields (CMFs).

A conservative matrix field of degree ``d`` is a pair of 2x2 matrices whose
entries are polynomials of total degree ``<= d`` in ``x, y`` satisfying

    MX(x, y) * MY(x + 1, y) == MY(x, y) * MX(x, y + 1).

This module provides :class:`PolyMatrix`, a light-weight 2x2 polynomial matrix
container.  It stores one coefficient array of shape ``(2, 2, nmon)`` where
``nmon`` is the number of monomials up to the matrix degree (see
:func:`monomials_upto`).  Arrays are either ``float64`` (the numerical stage)
or ``dtype=object`` holding exact :mod:`sympy` numbers (the rational/exact
stage); the two are never silently mixed: an operation involving one exact and
one floating operand promotes to floating point.

The numerical search does *not* use :meth:`PolyMatrix.matmul`; it uses the
bilinear coefficient tensor in :mod:`ramanujan.cmf.residual`, which is much
faster.  ``PolyMatrix`` is the human-readable / exact representation used by
tests, by the rational reconstruction stage and by the CLI output.
"""

from __future__ import annotations

from math import comb
from typing import Sequence

import numpy as np
import sympy

__all__ = ["monomials_upto", "PolyMatrix"]

X_SYMBOL = sympy.Symbol("x")
Y_SYMBOL = sympy.Symbol("y")


def monomials_upto(degree: int) -> list[tuple[int, int]]:
    """Deterministic monomial order ``x**i * y**j`` for ``i + j <= degree``.

    Ordered by total degree, then by decreasing ``i``::

        monomials_upto(2) == [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]

    The order is part of the public contract: coefficient vectors flattened
    from :class:`PolyMatrix` and from the bilinear residual tensor use it.
    """
    if degree < 0:
        raise ValueError(f"degree must be >= 0, got {degree}")
    return [(i, total - i) for total in range(degree + 1) for i in range(total, -1, -1)]


def _monomial_index(degree: int) -> dict[tuple[int, int], int]:
    return {m: k for k, m in enumerate(monomials_upto(degree))}


def _degree_from_nmon(nmon: int) -> int:
    degree = 0
    while len(monomials_upto(degree)) < nmon:
        degree += 1
    return degree


def _is_exact_array(arr: np.ndarray) -> bool:
    return arr.dtype == object


def _is_zero(value) -> bool:
    """Exactness-safe zero test for a polynomial coefficient."""
    if value is None:
        return True
    try:
        return bool(value == 0)
    except (TypeError, ValueError):  # pragma: no cover - defensive
        return False


def _to_float(value) -> float:
    if isinstance(value, sympy.Basic):
        return float(value)
    return float(value)


class PolyMatrix:
    """A 2x2 matrix of bivariate polynomials with total degree bound.

    Parameters
    ----------
    coeffs:
        Array of shape ``(2, 2, nmon)`` with ``nmon == len(monomials_upto(degree))``.
        ``dtype=object`` coefficients are treated as exact (normally sympy numbers).
    degree:
        Total-degree bound; inferred from ``nmon`` when omitted.
    """

    __slots__ = ("coeffs", "degree")

    def __init__(self, coeffs: np.ndarray, degree: int | None = None):
        arr = np.asarray(coeffs)
        if arr.ndim != 3 or arr.shape[0] != 2 or arr.shape[1] != 2:
            raise ValueError(f"coefficients must have shape (2, 2, nmon), got {arr.shape}")
        nmon = arr.shape[2]
        if degree is None:
            degree = _degree_from_nmon(nmon)
        if len(monomials_upto(degree)) != nmon:
            raise ValueError(
                f"{nmon} monomials is not the monomial count of a total-degree bound "
                f"(inferred degree {degree})"
            )
        self.coeffs = arr
        self.degree = int(degree)

    # ------------------------------------------------------------------ #
    # constructors
    # ------------------------------------------------------------------ #
    @classmethod
    def from_coefficients(cls, coeffs, degree: int | None = None) -> "PolyMatrix":
        """Plain constructor wrapper (``degree`` may be omitted)."""
        return cls(coeffs, degree=degree)

    @classmethod
    def zero(cls, degree: int, exact: bool = False) -> "PolyMatrix":
        """The 2x2 zero matrix of total-degree bound ``degree``."""
        dtype = object if exact else np.float64
        arr = np.zeros((2, 2, len(monomials_upto(degree))), dtype=dtype)
        return cls(arr, degree=degree)

    @classmethod
    def constant(cls, matrix, degree: int | None = None) -> "PolyMatrix":
        """A constant 2x2 matrix (only the constant monomial is non-zero)."""
        if degree is None:
            degree = 0
        nmon = len(monomials_upto(degree))
        values = np.asarray(matrix, dtype=object)
        exact = any(isinstance(v, sympy.Basic) for v in values.ravel())
        dtype = object if exact else np.float64
        arr = np.zeros((2, 2, nmon), dtype=dtype)
        for i in range(2):
            for j in range(2):
                arr[i, j, 0] = values[i, j]
        return cls(arr, degree=degree)

    @classmethod
    def from_polynomials(cls, nested: Sequence[Sequence]) -> "PolyMatrix":
        """Build from a 2x2 nested sequence of sympy polynomials in ``x, y``."""
        return cls.from_sympy(sympy.Matrix(nested))

    @classmethod
    def from_sympy(cls, mat, degree: int | None = None) -> "PolyMatrix":
        """Build from a sympy 2x2 matrix of polynomials in ``x, y`` (exact)."""
        if not isinstance(mat, sympy.MatrixBase):
            mat = sympy.Matrix(mat)
        if mat.shape != (2, 2):
            raise ValueError(f"expected a 2x2 sympy matrix, got shape {mat.shape}")
        polys = {}
        max_degree = 0
        for i in range(2):
            for j in range(2):
                entry = sympy.expand(mat[i, j])
                try:
                    poly = sympy.Poly(entry, X_SYMBOL, Y_SYMBOL)
                except sympy.PolynomialError as exc:  # e.g. free symbols other than x, y
                    raise ValueError(
                        f"entry ({i},{j}) = {entry} is not a polynomial in x, y"
                    ) from exc
                polys[(i, j)] = poly
                max_degree = max(max_degree, poly.total_degree())
        if degree is None:
            degree = max_degree
        if max_degree > degree:
            raise ValueError(
                f"matrix entries have total degree {max_degree} > requested degree {degree}"
            )
        monos = monomials_upto(degree)
        arr = np.zeros((2, 2, len(monos)), dtype=object)
        for i in range(2):
            for j in range(2):
                for k, (a, b) in enumerate(monos):
                    arr[i, j, k] = polys[(i, j)].coeff_monomial(X_SYMBOL**a * Y_SYMBOL**b)
        return cls(arr, degree=degree)

    # ------------------------------------------------------------------ #
    # basic queries
    # ------------------------------------------------------------------ #
    @property
    def nmon(self) -> int:
        return self.coeffs.shape[2]

    @property
    def is_exact(self) -> bool:
        """True when coefficients are stored as exact (sympy) numbers."""
        return _is_exact_array(self.coeffs)

    def coefficients(self) -> np.ndarray:
        """Raw coefficient array of shape ``(2, 2, nmon)`` (a copy)."""
        return np.array(self.coeffs, copy=True)

    def coefficient(self, row: int, col: int, i: int, j: int):
        """Coefficient of ``x**i * y**j`` in entry ``(row, col)``."""
        if i + j > self.degree:
            return sympy.Integer(0) if self.is_exact else 0.0
        idx = _monomial_index(self.degree)[(i, j)]
        return self.coeffs[row, col, idx]

    def is_zero(self) -> bool:
        return all(_is_zero(c) for c in self.coeffs.ravel())

    def to_sympy(self) -> sympy.Matrix:
        """Convert to a sympy ``2x2`` matrix of expanded polynomials."""
        monos = monomials_upto(self.degree)
        entries = []
        for i in range(2):
            for j in range(2):
                expr = sympy.Integer(0)
                for k, (a, b) in enumerate(monos):
                    c = self.coeffs[i, j, k]
                    if _is_zero(c):
                        continue
                    term = sympy.sympify(c) * X_SYMBOL**a * Y_SYMBOL**b
                    expr += term
                entries.append(sympy.expand(expr))
        return sympy.Matrix(2, 2, entries)

    # ------------------------------------------------------------------ #
    # arithmetic
    # ------------------------------------------------------------------ #
    def copy(self) -> "PolyMatrix":
        return PolyMatrix(np.array(self.coeffs, copy=True), degree=self.degree)

    def _coerce(self, other) -> "PolyMatrix":
        if isinstance(other, PolyMatrix):
            return other
        return PolyMatrix.from_sympy(sympy.Matrix(other))

    def _promote(self, other: "PolyMatrix") -> tuple["PolyMatrix", "PolyMatrix", bool]:
        """Bring both operands to a common degree; return ``(a, b, exact)``."""
        degree = max(self.degree, other.degree)
        exact = self.is_exact and other.is_exact

        def embed(pm: PolyMatrix) -> PolyMatrix:
            if pm.degree == degree and pm.is_exact == exact:
                return pm
            idx_old = _monomial_index(pm.degree)
            idx_new = _monomial_index(degree)
            dtype = object if exact else np.float64
            arr = np.zeros((2, 2, len(monomials_upto(degree))), dtype=dtype)
            for i in range(2):
                for j in range(2):
                    for mono, k_old in idx_old.items():
                        value = pm.coeffs[i, j, k_old]
                        if exact:
                            value = sympy.sympify(value)
                        else:
                            value = _to_float(value)
                        arr[i, j, idx_new[mono]] = value
            return PolyMatrix(arr, degree=degree)

        return embed(self), embed(other), exact

    def add(self, other) -> "PolyMatrix":
        a, b, exact = self._promote(self._coerce(other))
        dtype = object if exact else np.float64
        out = np.zeros(a.coeffs.shape, dtype=dtype)
        for i in range(2):
            for j in range(2):
                for k in range(a.nmon):
                    x1 = a.coeffs[i, j, k]
                    x2 = b.coeffs[i, j, k]
                    if exact:
                        out[i, j, k] = sympy.sympify(x1) + sympy.sympify(x2)
                    else:
                        out[i, j, k] = x1 + x2
        return PolyMatrix(out, degree=a.degree)

    def sub(self, other) -> "PolyMatrix":
        a, b, exact = self._promote(self._coerce(other))
        dtype = object if exact else np.float64
        out = np.zeros(a.coeffs.shape, dtype=dtype)
        for i in range(2):
            for j in range(2):
                for k in range(a.nmon):
                    x1 = a.coeffs[i, j, k]
                    x2 = b.coeffs[i, j, k]
                    if exact:
                        out[i, j, k] = sympy.sympify(x1) - sympy.sympify(x2)
                    else:
                        out[i, j, k] = x1 - x2
        return PolyMatrix(out, degree=a.degree)

    def neg(self) -> "PolyMatrix":
        return self.scalar_mul(-1)

    def scalar_mul(self, factor) -> "PolyMatrix":
        exact = self.is_exact and isinstance(factor, sympy.Basic)
        dtype = object if exact else np.float64
        out = np.zeros(self.coeffs.shape, dtype=dtype)
        for i in range(2):
            for j in range(2):
                for k in range(self.nmon):
                    if exact:
                        out[i, j, k] = sympy.sympify(self.coeffs[i, j, k]) * factor
                    else:
                        out[i, j, k] = _to_float(self.coeffs[i, j, k]) * float(factor)
        return PolyMatrix(out, degree=self.degree)

    def __add__(self, other) -> "PolyMatrix":
        return self.add(other)

    def __sub__(self, other) -> "PolyMatrix":
        return self.sub(other)

    def __neg__(self) -> "PolyMatrix":
        return self.neg()

    def __mul__(self, factor) -> "PolyMatrix":
        return self.scalar_mul(factor)

    __rmul__ = __mul__

    def matmul(self, other: "PolyMatrix") -> "PolyMatrix":
        """Exact (or floating) matrix product, with the degree bound added."""
        other = self._coerce(other)
        out_degree = self.degree + other.degree
        monos_a = monomials_upto(self.degree)
        monos_b = monomials_upto(other.degree)
        out_monos = monomials_upto(out_degree)
        out_idx = {m: k for k, m in enumerate(out_monos)}
        exact = self.is_exact and other.is_exact
        dtype = object if exact else np.float64
        out = np.zeros((2, 2, len(out_monos)), dtype=dtype)
        for a in range(2):
            for b in range(2):
                for kk in range(2):
                    for p1, (i1, j1) in enumerate(monos_a):
                        c1 = self.coeffs[a, kk, p1]
                        if _is_zero(c1):
                            continue
                        for p2, (i2, j2) in enumerate(monos_b):
                            c2 = other.coeffs[kk, b, p2]
                            if _is_zero(c2):
                                continue
                            idx = out_idx[(i1 + i2, j1 + j2)]
                            if exact:
                                out[a, b, idx] += sympy.sympify(c1) * sympy.sympify(c2)
                            else:
                                out[a, b, idx] += c1 * c2
        return PolyMatrix(out, degree=out_degree)

    # ------------------------------------------------------------------ #
    # shift / evaluation
    # ------------------------------------------------------------------ #
    @staticmethod
    def _shift_monomial(i: int, j: int, x0, y0, exact: bool) -> dict[tuple[int, int], object]:
        """Coefficients of ``(x + x0)**i * (y + y0)**j`` as a monomial dict."""
        out: dict[tuple[int, int], object] = {}

        def powers_of(value):
            # value ** n for n up to max(i, j)
            result = [sympy.Integer(1) if exact else 1.0]
            if exact:
                value = sympy.sympify(value)
            else:
                value = float(value)
            for _ in range(max(i, j)):
                result.append(result[-1] * value)
            return result

        px = powers_of(x0)
        py = powers_of(y0)
        for k in range(i + 1):
            cx = comb(i, k) * px[i - k]
            for l in range(j + 1):
                cy = comb(j, l) * py[j - l]
                coefficient = cx * cy
                if exact:
                    coefficient = sympy.sympify(coefficient)
                if _is_zero(coefficient):
                    continue
                out[(k, l)] = coefficient
        return out

    def shift(self, x0, y0) -> "PolyMatrix":
        """Substitute ``x -> x + x0`` and ``y -> y + y0`` (degree preserving)."""
        mono_idx = _monomial_index(self.degree)
        exact = self.is_exact
        dtype = object if exact else np.float64
        out = np.zeros(self.coeffs.shape, dtype=dtype)
        cache: dict[tuple[int, int], dict[tuple[int, int], object]] = {}
        for a in range(2):
            for b in range(2):
                for m, (i, j) in enumerate(monomials_upto(self.degree)):
                    c = self.coeffs[a, b, m]
                    if _is_zero(c):
                        continue
                    if exact:
                        c = sympy.sympify(c)
                    key = (i, j)
                    if key not in cache:
                        cache[key] = self._shift_monomial(i, j, x0, y0, exact)
                    for (k, l), factor in cache[key].items():
                        idx = mono_idx[(k, l)]
                        if exact:
                            out[a, b, idx] += c * factor
                        else:
                            out[a, b, idx] += float(c) * float(factor)
        return PolyMatrix(out, degree=self.degree)

    def evaluate(self, x_value, y_value) -> np.ndarray:
        """Numerically evaluate the matrix at ``(x_value, y_value)`` -> float 2x2."""
        monos = monomials_upto(self.degree)
        values = np.array(
            [float(x_value) ** i * float(y_value) ** j for (i, j) in monos], dtype=float
        )
        coeffs = np.empty((2, 2, self.nmon), dtype=float)
        for i in range(2):
            for j in range(2):
                for k in range(self.nmon):
                    coeffs[i, j, k] = _to_float(self.coeffs[i, j, k])
        return np.einsum("abm,m->ab", coeffs, values)

    def equals(self, other) -> bool:
        """Exact structural equality (after expansion to a common degree)."""
        other = self._coerce(other)
        a, b, _ = self._promote(other)
        ma = a.to_sympy()
        mb = b.to_sympy()
        return all(sympy.expand(ma[i, j] - mb[i, j]) == 0 for i in range(2) for j in range(2))

    def __eq__(self, other) -> bool:  # noqa: D105 - explicit equality below
        try:
            return self.equals(other)
        except (TypeError, ValueError):
            return NotImplemented

    def __repr__(self) -> str:  # noqa: D105
        return f"PolyMatrix(degree={self.degree}, {self.to_sympy()!r})"

    def __str__(self) -> str:  # noqa: D105
        return str(self.to_sympy())
