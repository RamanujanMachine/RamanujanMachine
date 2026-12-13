"""Residual of the conservative matrix field condition and its analytic Jacobian.

The defining condition of a CMF is

    R(MX, MY) = MX * MY(x+1, y) - MY * MX(x, y+1) = 0.

Because ``R`` is *bilinear* in the coefficient vectors ``theta_x`` (for ``MX``)
and ``theta_y`` (for ``MY``) -- it is linear in each block separately -- we can
precompute a single integer tensor ``C`` with

    R_r(theta) = sum_{j,k} theta_x[j] * theta_y[k] * C[j, k, r].

The tensor ``C`` is built from the monomial basis only and therefore has small
integer entries; it gives residual, Jacobian and the linear operators used by
the exact completion stage from one cached object.  With ``n`` parameters per
matrix and ``nres`` residual coefficients:

* residual:        ``r    = einsum('j,k,jkr->r', tx, ty, C)``
* Jacobian w.r.t. ``theta_x``: ``Jx[j, r] = sum_k ty[k] C[j,k,r]``
* Jacobian w.r.t. ``theta_y``: ``Jy[k, r] = sum_j tx[j] C[j,k,r]``
* fixed ``MX`` operator ``L`` with ``L @ theta_y = r``:  ``L[r,k] = sum_j tx[j] C[j,k,r]``
* fixed ``MY`` operator ``M`` with ``M @ theta_x = r``:  ``M[r,j] = sum_k ty[k] C[j,k,r]``

Coefficient ordering is :func:`ramanujan.cmf.polymatrix.monomials_upto` (total
degree, then decreasing ``i``); the four matrix entries are stored row-major,
so the flattened parameter vector is ``[MX00 monomials, MX01, MX10, MX11]`` and
the residual vector analogously for the four entries of ``R``.
"""

from __future__ import annotations

from functools import lru_cache
from math import comb

import numpy as np

from .polymatrix import PolyMatrix, monomials_upto

__all__ = [
    "bilinear_tensor",
    "bilinear_tensor_float",
    "conservative_residual",
    "residual_and_jacobian",
    "build_linear_operator",
    "build_first_matrix_operator",
    "theta_from_polymatrices",
    "polymatrices_from_theta",
    "theta_from_matrix",
    "shifts_for_monomial",
]


def shifts_for_monomial(i: int, j: int, dx: int, dy: int) -> dict[tuple[int, int], int]:
    """Integer coefficients of ``(x+dx)**i * (y+dy)**j`` for integral shifts.

    Only used by the tensor builder, where the shifts are ``+1`` in exactly one
    variable; the general (arbitrary real/rational) substitution lives in
    :meth:`ramanujan.cmf.polymatrix.PolyMatrix.shift`.
    """
    out: dict[tuple[int, int], int] = {}
    for k in range(i + 1):
        cx = comb(i, k) * dx ** (i - k)
        if cx == 0:
            continue
        for l in range(j + 1):
            cy = comb(j, l) * dy ** (j - l)
            if cy == 0:
                continue
            out[(k, l)] = cx * cy
    return out


@lru_cache(maxsize=None)
def bilinear_tensor(degree: int) -> np.ndarray:
    """Exact integer bilinear tensor ``C[j, k, r]`` for total-degree ``degree``.

    Shape ``(n, n, nres)`` with ``n = 4 * nmon(degree)`` and
    ``nres = 4 * nmon(2 * degree)``.  ``dtype`` is ``int64``; the returned array
    is cached and marked read-only -- callers must not mutate it.
    """
    if degree < 0:
        raise ValueError(f"degree must be >= 0, got {degree}")
    monos = monomials_upto(degree)
    monos2 = monomials_upto(2 * degree)
    idx2 = {m: k for k, m in enumerate(monos2)}
    nmon = len(monos)
    nmon2 = len(monos2)
    n = 4 * nmon
    nres = 4 * nmon2
    tensor = np.zeros((n, n, nres), dtype=np.int64)

    shift_x = {m: shifts_for_monomial(m[0], m[1], 1, 0) for m in monos}
    shift_y = {m: shifts_for_monomial(m[0], m[1], 0, 1) for m in monos}

    for pj in range(4):
        a, b = divmod(pj, 2)
        for pk in range(4):
            c, d = divmod(pk, 2)
            term_a = b == c  # (E_j * E_k(x+1,y)) is non-zero at position (a, d)
            term_b = d == a  # (E_k * E_j(x,y+1)) is non-zero at position (c, b)
            if not term_a and not term_b:
                continue
            pos_a = 2 * a + d
            pos_b = 2 * c + b
            offset_a = pos_a * nmon2
            offset_b = pos_b * nmon2
            for mi, (i1, j1) in enumerate(monos):
                base_j = pj * nmon + mi
                for mk, (i2, j2) in enumerate(monos):
                    base_k = pk * nmon + mk
                    if term_a:
                        # monomial x^i1 y^j1 times shifted monomial (x+1)^i2 y^j2
                        for (k, l), coef in shift_x[(i2, j2)].items():
                            tensor[base_j, base_k, offset_a + idx2[(i1 + k, j1 + l)]] += coef
                    if term_b:
                        # - monomial x^i2 y^j2 times shifted monomial x^i1 (y+1)^j1
                        for (k, l), coef in shift_y[(i1, j1)].items():
                            tensor[base_j, base_k, offset_b + idx2[(i2 + k, j2 + l)]] -= coef
    tensor.flags.writeable = False
    return tensor


@lru_cache(maxsize=None)
def bilinear_tensor_float(degree: int) -> np.ndarray:
    """Floating point copy of :func:`bilinear_tensor` (cached, read-only)."""
    arr = bilinear_tensor(degree).astype(np.float64)
    arr.flags.writeable = False
    return arr


def polymatrices_from_theta(
    theta_x: np.ndarray, theta_y: np.ndarray, degree: int
) -> tuple[PolyMatrix, PolyMatrix]:
    """Build the two floating point :class:`PolyMatrix` objects from flat vectors."""
    nmon = len(monomials_upto(degree))
    mx = np.asarray(theta_x, dtype=float).reshape(2, 2, nmon)
    my = np.asarray(theta_y, dtype=float).reshape(2, 2, nmon)
    return PolyMatrix(mx, degree=degree), PolyMatrix(my, degree=degree)


def theta_from_polymatrices(mx: PolyMatrix, my: PolyMatrix) -> tuple[np.ndarray, np.ndarray]:
    """Flatten two (same degree) ``PolyMatrix`` objects into float vectors."""
    if mx.degree != my.degree:
        raise ValueError("both matrices must have the same degree bound")
    return (
        np.asarray(mx.coeffs, dtype=float).ravel(),
        np.asarray(my.coeffs, dtype=float).ravel(),
    )


def theta_from_matrix(mat, degree: int | None = None) -> np.ndarray:
    """Flatten a sympy 2x2 polynomial matrix into our float coefficient vector."""
    pm = PolyMatrix.from_sympy(mat if not isinstance(mat, PolyMatrix) else mat.to_sympy())
    if degree is not None and degree != pm.degree:
        pm = PolyMatrix.from_sympy(pm.to_sympy(), degree=degree)
    return np.asarray(pm.coeffs, dtype=float).ravel()


def conservative_residual(mx: PolyMatrix, my: PolyMatrix) -> np.ndarray:
    """All polynomial coefficients of ``MX*MY(x+1,y) - MY*MX(x,y+1)``.

    Entries are flattened entry-by-entry in monomial order (see module
    docstring).  The implementation deliberately uses :class:`PolyMatrix`
    arithmetic (independent of the bilinear tensor), which makes it a useful
    cross-check for the fast tensor path.
    """
    if not isinstance(mx, PolyMatrix):
        mx = PolyMatrix.from_sympy(mx)
    if not isinstance(my, PolyMatrix):
        my = PolyMatrix.from_sympy(my)
    residual = mx.matmul(my.shift(1, 0)).sub(my.matmul(mx.shift(0, 1)))
    return np.asarray(residual.coeffs, dtype=float).ravel()


def residual_and_jacobian(
    theta_x: np.ndarray, theta_y: np.ndarray, degree: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Residual vector and its analytic Jacobian blocks.

    Returns ``(r, Jx, Jy)`` where ``r`` has shape ``(nres,)``,
    ``Jx = d r / d theta_x`` has shape ``(nres, n)`` and
    ``Jy = d r / d theta_y`` has shape ``(nres, n)``.
    """
    tensor = bilinear_tensor_float(degree)
    tx = np.asarray(theta_x, dtype=float)
    ty = np.asarray(theta_y, dtype=float)
    r = np.einsum("j,k,jkr->r", tx, ty, tensor)
    jx = np.tensordot(ty, tensor, axes=([0], [1])).T.copy()
    jy = np.tensordot(tx, tensor, axes=([0], [0])).T.copy()
    return r, jx, jy


def build_linear_operator(theta_x: np.ndarray, degree: int) -> np.ndarray:
    """Operator ``L`` (shape ``(nres, n)``) with ``L @ theta_y = residual``.

    That is, fixing ``MX`` makes the condition linear in ``MY``; the nullspace
    of ``L`` is exactly the space of admissible second matrices.
    """
    tensor = bilinear_tensor_float(degree)
    tx = np.asarray(theta_x, dtype=float)
    return np.tensordot(tx, tensor, axes=([0], [0])).T.copy()


def build_first_matrix_operator(theta_y: np.ndarray, degree: int) -> np.ndarray:
    """Operator ``M`` (shape ``(nres, n)``) with ``M @ theta_x = residual``.

    Fixing ``MY`` makes the condition linear in ``MX``.
    """
    tensor = bilinear_tensor_float(degree)
    ty = np.asarray(theta_y, dtype=float)
    return np.tensordot(ty, tensor, axes=([0], [1])).T.copy()
