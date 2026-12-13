"""Rational reconstruction stage.

The numerical optimizer produces a floating point coefficient vector; the exact
stage needs a rational one.  For a genuine solution of the CMF equations with
rational coefficients the numerical vector is close to a rational vector, and
we recover it with :func:`mpmath.pslq` (one integer relation per coefficient)
and a continued-fraction fallback.  A candidate reconstruction is *never*
trusted on numerical grounds alone: the next stage (exact completion /
verification in :mod:`ramanujan.cmf.exact`) either produces an exact CMF or
rejects it.

Conventions
-----------
* ``tol`` is *relative* to the largest absolute value of the input vector.
* The global scale of a coefficient vector is a gauge freedom
  (``MX -> a*MX``, ``MY -> b*MY``); :func:`rationalize_matrix` therefore returns
  a **canonical primitive integer matrix**: denominators cleared, all
  coefficients divided by their gcd, and the global sign fixed so the first
  non-zero coefficient is positive.  The scale information is reported in the
  diagnostics dictionary.
* ``rationalize_vector`` returns rational approximations of *all* values in
  their original scale: first the vector is scaled by ``scale = max|v|``, each
  scaled coefficient is rationalized with PSLQ, and the scale itself is
  rationalized as well (it must be rational, otherwise the input does not look
  rational and reconstruction fails).
"""

from __future__ import annotations

import math

import mpmath
import numpy as np
import sympy

from .polymatrix import monomials_upto

__all__ = [
    "rationalize_vector",
    "rationalize_matrix",
    "canonical_primitive_form",
    "canonical_primitive_matrix",
    "matrix_from_coefficient_vector",
]

_PSLQ_PRECISION = 60


def _pslq_rational(value: float, max_denominator: int, tol: float) -> sympy.Rational | None:
    """Recover a rational ``p/q`` with ``|value - p/q| <= tol`` via one PSLQ run."""
    try:
        with mpmath.workdps(_PSLQ_PRECISION):
            relation = mpmath.pslq(
                [mpmath.mpf(value), mpmath.mpf(1)],
                tol=mpmath.mpf(tol),
                maxcoeff=int(max_denominator),
                maxsteps=1000,
            )
    except (ValueError, ZeroDivisionError):  # pragma: no cover - defensive
        return None
    if not relation or len(relation) < 2:
        return None
    a, b = int(relation[0]), int(relation[1])
    if a == 0:
        return None
    numerator, denominator = -b, a
    if denominator < 0:
        numerator, denominator = -numerator, -denominator
    if denominator > max_denominator or abs(numerator) > max_denominator:
        return None
    candidate = sympy.Rational(numerator, denominator)
    if abs(float(candidate) - value) > tol:
        return None
    return candidate


def _continued_fraction_rational(
    value: float, max_denominator: int, tol: float
) -> sympy.Rational | None:
    """Continued-fraction fallback for :func:`rationalize_vector`."""
    magnitude = abs(float(value))
    sign = -1 if value < 0 else 1
    p_prev, q_prev = 1, 0  # p_{-1}, q_{-1}
    p_prev2, q_prev2 = 0, 1  # p_{-2}, q_{-2}
    x = magnitude
    for _ in range(200):
        a = math.floor(x)
        p = a * p_prev + p_prev2
        q = a * q_prev + q_prev2
        if q > max_denominator:
            return None
        if q > 0 and abs(magnitude - p / q) <= tol:
            return sign * sympy.Rational(p, q)
        residual = x - a
        if residual <= 0.0:
            return None
        p_prev2, p_prev = p_prev, p
        q_prev2, q_prev = q_prev, q
        x = 1.0 / residual
    return None


def rationalize_vector(
    values: np.ndarray | list,
    max_denominator: int = 10**6,
    tol: float = 1e-10,
) -> tuple[list[sympy.Rational] | None, dict]:
    """Reconstruct a rational vector from floating point coefficients.

    Returns ``(rationals, diagnostics)``; ``rationals`` is ``None`` when some
    coefficient cannot be reconstructed within ``tol`` (relative to
    ``max|values|``) or when the overall scale itself is not rational.

    Diagnostics keys: ``scale`` (max absolute value), ``scaled_rationals``,
    ``max_denominator_used``, ``max_error`` (absolute), ``relative_error``,
    ``method_counts``, ``failed_indices`` and ``reason`` on failure.
    """
    array = np.asarray(values, dtype=float)
    if array.ndim != 1:
        raise ValueError(f"expected a 1-d array, got shape {array.shape}")
    if array.size == 0:
        return [], {"scale": 0.0, "reason": "empty input"}
    scale = float(np.max(np.abs(array)))
    diagnostics: dict = {"scale": scale, "methods": {}, "failed_indices": []}
    if scale == 0.0:
        diagnostics["max_error"] = 0.0
        diagnostics["relative_error"] = 0.0
        diagnostics["max_denominator_used"] = 1
        return [sympy.Integer(0) for _ in array], diagnostics
    if not np.all(np.isfinite(array)):
        diagnostics["reason"] = "non-finite input values"
        return None, diagnostics
    scaled = array / scale
    zero_threshold = max(tol * 0.1, 1e-15)
    scaled_rationals: list[sympy.Rational | None] = []
    methods: dict[str, int] = {}
    for index, value in enumerate(scaled):
        if abs(value) <= zero_threshold:
            scaled_rationals.append(sympy.Integer(0))
            methods["zero"] = methods.get("zero", 0) + 1
            continue
        candidate = _pslq_rational(float(value), max_denominator, tol)
        method = "pslq"
        if candidate is None:
            candidate = _continued_fraction_rational(
                float(value), max_denominator, tol
            )
            method = "continued_fraction"
        if candidate is None:
            diagnostics["failed_indices"].append(index)
            methods["failed"] = methods.get("failed", 0) + 1
            scaled_rationals.append(None)
        else:
            scaled_rationals.append(candidate)
            methods[method] = methods.get(method, 0) + 1
    diagnostics["methods"] = methods
    if diagnostics["failed_indices"]:
        diagnostics["reason"] = "some coefficients are not rational within tolerance"
        return None, diagnostics
    scale_rational = _pslq_rational(float(scale), max_denominator, tol * scale / max(scale, 1e-300))
    if scale_rational is None:
        scale_rational = _continued_fraction_rational(float(scale), max_denominator, tol)
    if scale_rational is None:
        diagnostics["reason"] = "global scale is not rational within tolerance"
        return None, diagnostics
    absolute = [r * scale_rational for r in scaled_rationals]  # type: ignore[operator]
    # Common denominator and absolute reconstruction error.
    common_denominator = 1
    for r in absolute:
        common_denominator = int(sympy.ilcm(common_denominator, int(r.q)))
    diagnostics["max_denominator_used"] = common_denominator
    if common_denominator > max_denominator:
        diagnostics["reason"] = (
            "common denominator of the reconstruction exceeds max_denominator"
        )
        return None, diagnostics
    numerators = [int(r * common_denominator) for r in absolute]
    errors = [
        abs(float(array[i]) - float(sympy.Rational(numerators[i], common_denominator)))
        for i in range(array.size)
    ]
    max_error = float(np.max(errors))
    diagnostics["scaled_rationals"] = scaled_rationals
    diagnostics["scale_rational"] = scale_rational
    diagnostics["max_error"] = max_error
    diagnostics["relative_error"] = max_error / scale
    if max_error > tol * scale:
        diagnostics["reason"] = "reconstruction error exceeds tolerance"
        return None, diagnostics
    return absolute, diagnostics


def matrix_from_coefficient_vector(
    coefficients: list[sympy.Rational], degree: int
) -> sympy.Matrix:
    """Assemble a sympy 2x2 polynomial matrix from a canonical-order vector."""
    nmon = len(monomials_upto(degree))
    if len(coefficients) != 4 * nmon:
        raise ValueError(
            f"expected {4 * nmon} coefficients for degree {degree}, got {len(coefficients)}"
        )
    x, y = sympy.Symbol("x"), sympy.Symbol("y")
    entries: list[sympy.Expr] = []
    for position in range(4):
        expression: sympy.Expr = sympy.Integer(0)
        for k, (i, j) in enumerate(monomials_upto(degree)):
            coefficient = coefficients[position * nmon + k]
            if coefficient:
                expression += coefficient * x**i * y**j
        entries.append(sympy.expand(expression))
    return sympy.Matrix(2, 2, entries)


def _primitive_integer_vector(rationals: list[sympy.Rational]) -> list[int]:
    """Clear denominators, divide by gcd and normalise the sign of a coefficient vector."""
    if not rationals:
        return []
    common = 1
    for value in rationals:
        common = int(sympy.ilcm(common, int(sympy.Rational(value).q)))
    integers = [int(sympy.Rational(value) * common) for value in rationals]
    divisor = 0
    for value in integers:
        divisor = math.gcd(divisor, abs(value))
    if divisor > 1:
        integers = [value // divisor for value in integers]
    for value in integers:
        if value != 0:
            if value < 0:
                integers = [-v for v in integers]
            break
    return integers


def _polynomial_matrix_degree(matrix: sympy.Matrix) -> int:
    x, y = sympy.Symbol("x"), sympy.Symbol("y")
    degree = 0
    for i in range(2):
        for j in range(2):
            entry = sympy.expand(matrix[i, j])
            if entry == 0:
                continue
            degree = max(degree, int(sympy.Poly(entry, x, y).total_degree()))
    return degree


def canonical_primitive_matrix(matrix, degree: int | None = None) -> sympy.Matrix:
    """Canonical primitive integer form of a 2x2 *polynomial* matrix.

    Denominators are cleared, all coefficients divided by their gcd and the
    global sign fixed so that the first non-zero coefficient is positive.  The
    result is the canonical representative of the matrix up to the global
    scaling gauge (``MX -> a*MX`` / ``MY -> b*MY``).
    """
    mat = sympy.Matrix(matrix)
    if mat.shape != (2, 2):
        raise ValueError(f"expected a 2x2 matrix, got shape {mat.shape}")
    if degree is None:
        degree = _polynomial_matrix_degree(mat)
    x, y = sympy.Symbol("x"), sympy.Symbol("y")
    rationals: list[sympy.Rational] = []
    for position in range(4):
        entry = sympy.expand(mat[position // 2, position % 2])
        for i, j in monomials_upto(degree):
            rationals.append(sympy.Rational(entry.coeff(x, i).coeff(y, j)))
    integers = _primitive_integer_vector(rationals)
    return matrix_from_coefficient_vector([sympy.Integer(v) for v in integers], degree)


def canonical_primitive_form(matrix) -> sympy.Matrix:
    """Clear denominators / divide by gcd / normalise sign for a numeric 2x2 matrix.

    The entries must be rational *numbers* (use :func:`canonical_primitive_matrix`
    for polynomial matrices).
    """
    mat = sympy.Matrix(matrix)
    if mat.shape != (2, 2):
        raise ValueError(f"expected a 2x2 matrix, got shape {mat.shape}")
    entries = [sympy.Rational(sympy.expand(mat[i, j])) for i in range(2) for j in range(2)]
    return sympy.Matrix(2, 2, _primitive_integer_vector(entries))


def rationalize_matrix(
    theta: np.ndarray,
    degree: int,
    max_denominator: int = 10**6,
    tol: float = 1e-10,
) -> tuple[sympy.Matrix | None, dict]:
    """Reconstruct a canonical rational 2x2 polynomial matrix from ``theta``.

    ``theta`` is the flattened floating point coefficient vector of one matrix
    (canonical order, see :func:`ramanujan.cmf.residual.residual_and_jacobian`).
    Returns ``(matrix, diagnostics)``; ``matrix`` is ``None`` when
    reconstruction fails.  The returned matrix is in canonical primitive
    integer form, i.e. defined up to the global scaling gauge.
    """
    nmon = len(monomials_upto(degree))
    array = np.asarray(theta, dtype=float).ravel()
    if array.size != 4 * nmon:
        raise ValueError(
            f"expected {4 * nmon} coefficients for degree {degree}, got {array.size}"
        )
    rationals, diagnostics = rationalize_vector(
        array, max_denominator=max_denominator, tol=tol
    )
    if rationals is None:
        return None, diagnostics
    matrix = matrix_from_coefficient_vector(rationals, degree)
    diagnostics["reconstruction_error"] = float(
        np.max(np.abs(array - np.array([float(r) for r in rationals])))
    )
    diagnostics["scale"] = float(diagnostics.get("scale", 0.0))
    return canonical_primitive_matrix(matrix, degree), diagnostics
