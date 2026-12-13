"""Exact stage: verification, exact completion of the missing matrix, checks.

Nothing in this module uses floating point for the final answer: matrices are
sympy ``Matrix`` objects with rational entries, the linear systems are built
from the exact integer bilinear tensor of :mod:`ramanujan.cmf.residual`, and
their nullspaces are computed over ``QQ`` with sympy.  A candidate is accepted
only if the exact polynomial identity

    MX(x, y) * MY(x + 1, y) - MY(x, y) * MX(x, y + 1) == 0

holds after expansion.

Exact completion
----------------
For a fixed ``MX`` the CMF condition is *linear* in the entries of ``MY``::

    sum_j theta_x[j] * C[j, k, r]  (summed over j)  times  theta_y[k] = 0
    =>    L @ theta_y = 0,      L[r, k] = sum_j theta_x[j] * C[j, k, r].

So the admissible second matrices form the rational nullspace of a rational
matrix.  If the nullspace is one-dimensional, its generator (canonicalised to a
primitive integer matrix) is the unique second matrix up to a rational scalar.
If the nullspace has higher dimension, any non-zero rational combination is a
valid second matrix; an optional numerical ``numeric_my`` is used to choose the
combination closest to the numerically found one (exact rational least squares
on the Gram matrix when the dimension exceeds one; for a one-dimensional
nullspace the scale is irrelevant and the primitive integer generator is used).

Canonical form: denominators are cleared, coefficients divided by their gcd and
the global sign is fixed so the first non-zero coefficient is positive.  This is
the canonical representative up to the ``MY -> b*MY`` gauge.
"""

from __future__ import annotations

import itertools
import time

import numpy as np
import sympy
from sympy.matrices.exceptions import NonInvertibleMatrixError

from .polymatrix import PolyMatrix, monomials_upto
from .rationalize import canonical_primitive_matrix, matrix_from_coefficient_vector
from .residual import bilinear_tensor

__all__ = [
    "verify_conservative",
    "complete_second_matrix",
    "complete_first_matrix",
    "nondegeneracy_checks",
    "detect_pure_gauge",
    "proportional_ratio",
    "gauge_equivalence_search",
    "matrix_degree",
]

_X = sympy.Symbol("x")
_Y = sympy.Symbol("y")


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def _as_sympy_matrix(matrix) -> sympy.Matrix:
    if isinstance(matrix, PolyMatrix):
        return matrix.to_sympy()
    if isinstance(matrix, sympy.MatrixBase):
        result = sympy.Matrix(matrix)
    else:
        result = sympy.Matrix(matrix)
    if result.shape != (2, 2):
        raise ValueError(f"expected a 2x2 matrix, got shape {result.shape}")
    return result


def _shift_x(matrix: sympy.Matrix, amount: int = 1) -> sympy.Matrix:
    return matrix.subs({_X: _X + amount}, simultaneous=True)


def _shift_y(matrix: sympy.Matrix, amount: int = 1) -> sympy.Matrix:
    return matrix.subs({_Y: _Y + amount}, simultaneous=True)


def _is_zero_matrix(matrix: sympy.Matrix) -> bool:
    return all(sympy.expand(matrix[i, j]) == 0 for i in range(2) for j in range(2))


def matrix_degree(matrix) -> int:
    """Maximum total degree of the entries of a 2x2 polynomial matrix."""
    mat = _as_sympy_matrix(matrix)
    degree = 0
    for i in range(2):
        for j in range(2):
            entry = sympy.expand(mat[i, j])
            if entry == 0:
                continue
            poly = sympy.Poly(entry, _X, _Y)
            degree = max(degree, int(poly.total_degree()))
    return degree


def _integer_coefficient_vector(matrix: sympy.Matrix, degree: int) -> np.ndarray:
    """Integer coefficient vector of ``matrix`` (denominators cleared).

    Raises ``ValueError`` for coefficient vectors whose cleared denominator is
    uncomfortably large (this only happens for spurious rationalisations of
    irrational numerical data; exact completion of such a candidate is
    meaningless and would risk int64 overflow).
    """
    monos = monomials_upto(degree)
    rationals = []
    for position in range(4):
        entry = sympy.expand(matrix[position // 2, position % 2])
        for i, j in monos:
            coefficient = entry.coeff(_X, i).coeff(_Y, j)
            rationals.append(sympy.Rational(coefficient))
    common = 1
    for value in rationals:
        common = int(sympy.ilcm(common, int(value.q)))
        if common > 10**15:
            raise ValueError(
                f"denominator of the matrix entries is too large ({common}); "
                "the candidate does not look rational"
            )
    integers = [int(value * common) for value in rationals]
    if any(abs(value) > 10**15 for value in integers):  # pragma: no cover - defensive
        raise ValueError("cleared-denominator coefficients are too large")
    return np.array(integers, dtype=np.int64)


def proportional_ratio(matrix_a, matrix_b) -> sympy.Rational | None:
    """Return ``c`` with ``matrix_b == c * matrix_a``, or ``None``.

    Exact test used to compare a recovered matrix with a published fixture up to
    the (rational) scaling gauge ``MX -> a*MX`` / ``MY -> b*MY``.
    """
    mat_a = _as_sympy_matrix(matrix_a)
    mat_b = _as_sympy_matrix(matrix_b)

    def coefficient_dict(expression):
        expression = sympy.expand(expression)
        if expression == 0:
            return {}
        poly = sympy.Poly(expression, _X, _Y)
        return {monom: sympy.Rational(coeff) for monom, coeff in poly.terms()}

    ratio: sympy.Rational | None = None
    for i in range(2):
        for j in range(2):
            coefficients_a = coefficient_dict(mat_a[i, j])
            coefficients_b = coefficient_dict(mat_b[i, j])
            if not coefficients_a:
                if coefficients_b:
                    return None
                continue
            if set(coefficients_a) != set(coefficients_b):
                return None
            for monom, value_a in coefficients_a.items():
                candidate = coefficients_b[monom] / value_a
                if ratio is None:
                    ratio = candidate
                elif candidate != ratio:
                    return None
    return ratio


def gauge_equivalence_search(
    matrix_x1,
    matrix_y1,
    matrix_x2,
    matrix_y2,
    max_coeff: int = 1,
    *,
    tol: float = 1e-8,
) -> dict:
    """Bounded exact certificate of gauge equivalence between two rational fields.

    The gauge group of the problem is ``MX -> a G MX G^{-1}``,
    ``MY -> b G MY G^{-1}`` with ``G in GL_2(Q)``, ``a, b in Q*``.  This helper
    searches integer gauge matrices ``G`` with entries in
    ``[-max_coeff, max_coeff]`` and ``det(G) != 0`` (a *bounded* search, not a
    complete decision procedure), filters them with a fast floating point
    pre-check and then proves the surviving candidates exactly with
    :func:`proportional_ratio`.  Returns a dictionary with ``found``, ``G``,
    ``scale_x``, ``scale_y`` (the exact rational scales ``a``, ``b``) and
    diagnostic counters.

    Used by the experiment to certify that the field recovered by the
    structured fallback is the published ``e`` field up to gauge.
    """
    mat_x1 = _as_sympy_matrix(matrix_x1)
    mat_y1 = _as_sympy_matrix(matrix_y1)
    mat_x2 = _as_sympy_matrix(matrix_x2)
    mat_y2 = _as_sympy_matrix(matrix_y2)
    degree = max(
        matrix_degree(mat_x1),
        matrix_degree(mat_y1),
        matrix_degree(mat_x2),
        matrix_degree(mat_y2),
    )
    canonical_x1 = canonical_primitive_matrix(mat_x1)
    canonical_y1 = canonical_primitive_matrix(mat_y1)
    canonical_x2 = canonical_primitive_matrix(mat_x2)
    canonical_y2 = canonical_primitive_matrix(mat_y2)

    def coefficient_array(matrix):
        pm = PolyMatrix.from_sympy(matrix, degree=degree)
        return np.asarray(pm.coeffs, dtype=float)

    target_x = coefficient_array(canonical_x2).ravel()
    target_y = coefficient_array(canonical_y2).ravel()
    source_x = coefficient_array(canonical_x1)
    source_y = coefficient_array(canonical_y1)

    candidates: list[tuple[tuple[int, int, int, int], float]] = []
    for entries in itertools.product(range(-max_coeff, max_coeff + 1), repeat=4):
        determinant = entries[0] * entries[3] - entries[1] * entries[2]
        if determinant == 0:
            continue
        candidates.append((entries, float(determinant)))
    if not candidates:
        return {"found": False, "reason": "empty gauge candidate set", "checked": 0}
    gauge_matrices = np.array(
        [[[entries[0], entries[1]], [entries[2], entries[3]]] for entries, _ in candidates],
        dtype=float,
    )
    determinants = np.array([det for _, det in candidates], dtype=float)
    inverses = np.stack(
        [
            np.array([[g[1, 1], -g[0, 1]], [-g[1, 0], g[0, 0]]]) / det
            for g, det in zip(gauge_matrices, determinants)
        ]
    )

    def proportional_errors(source: np.ndarray, target: np.ndarray) -> np.ndarray:
        transformed = np.einsum("bac,cem,bed->badm", gauge_matrices, source, inverses)
        flat = transformed.reshape(transformed.shape[0], -1)
        norms = np.linalg.norm(flat, axis=1)
        target_norm = np.linalg.norm(target)
        safe = norms > 0
        normalized = np.zeros_like(flat)
        normalized[safe] = flat[safe] / norms[safe, None]
        dots = normalized @ (target / target_norm)
        return 1.0 - np.abs(dots)

    errors = np.maximum(proportional_errors(source_x, target_x), proportional_errors(source_y, target_y))
    precise_indices = np.where(errors < tol)[0]
    diagnostics: dict = {
        "checked": len(candidates),
        "prefiltered": int(precise_indices.size),
        "max_coeff": max_coeff,
    }
    # Exact confirmation, preferring gauge matrices with small entries.
    order = sorted(
        precise_indices,
        key=lambda index: (max(abs(value) for value in candidates[index][0]), candidates[index][0]),
    )
    for index in order:
        entries = candidates[index][0]
        gauge = sympy.Matrix(2, 2, list(entries))
        gauge_inverse = gauge.inv()
        transformed_x = sympy.expand(gauge * canonical_x1 * gauge_inverse)
        ratio_x = proportional_ratio(transformed_x, canonical_x2)
        if ratio_x is None or ratio_x == 0:
            continue
        transformed_y = sympy.expand(gauge * canonical_y1 * gauge_inverse)
        ratio_y = proportional_ratio(transformed_y, canonical_y2)
        if ratio_y is None or ratio_y == 0:
            continue
        # Convert the canonical normalisation scales back to the original matrices.
        scale_x1 = proportional_ratio(mat_x1, canonical_x1)
        scale_x2 = proportional_ratio(mat_x2, canonical_x2)
        scale_y1 = proportional_ratio(mat_y1, canonical_y1)
        scale_y2 = proportional_ratio(mat_y2, canonical_y2)
        if None in (scale_x1, scale_x2, scale_y1, scale_y2):
            continue
        global_a = ratio_x * scale_x2 / scale_x1
        global_b = ratio_y * scale_y2 / scale_y1
        check_x = proportional_ratio(sympy.expand(gauge * mat_x1 * gauge_inverse), mat_x2)
        check_y = proportional_ratio(sympy.expand(gauge * mat_y1 * gauge_inverse), mat_y2)
        if check_x != global_a or check_y != global_b:
            continue
        diagnostics.update(
            {
                "found": True,
                "G": gauge,
                "scale_x": global_a,
                "scale_y": global_b,
                "reason": (
                    "matrix_x2 == scale_x * G * matrix_x1 * G^-1 and "
                    "matrix_y2 == scale_y * G * matrix_y1 * G^-1, exactly"
                ),
            }
        )
        return diagnostics
    diagnostics["found"] = False
    diagnostics["G"] = None
    diagnostics["reason"] = "no gauge matrix with entries in the searched range"
    return diagnostics


# --------------------------------------------------------------------------- #
# exact verification
# --------------------------------------------------------------------------- #
def verify_conservative(matrix_x, matrix_y) -> bool:
    """Exact check of ``MX*MY(x+1,y) == MY*MX(x,y+1)`` (sympy expand)."""
    mat_x = _as_sympy_matrix(matrix_x)
    mat_y = _as_sympy_matrix(matrix_y)
    residual = sympy.expand(
        mat_x * _shift_x(mat_y) - mat_y * _shift_y(mat_x)
    )
    return all(sympy.expand(residual[i, j]) == 0 for i in range(2) for j in range(2))


# --------------------------------------------------------------------------- #
# exact completion
# --------------------------------------------------------------------------- #
def _choose_nullspace_combination(
    basis: list[sympy.Matrix],
    numeric_other: np.ndarray | None,
) -> list[sympy.Rational]:
    """Pick a rational vector in the span of ``basis``."""
    if len(basis) == 1 or numeric_other is None:
        return [sympy.Rational(value) for value in basis[0]]
    target = np.asarray(numeric_other, dtype=float).ravel()
    n = basis[0].shape[0]
    if target.size != n:
        return [sympy.Rational(value) for value in basis[0]]
    # Exact least squares over QQ on the normal equations.  The floating point
    # target is interpreted as the exact rational number it represents; this is
    # only used to select a direction inside the nullspace.
    basis_rows = [[sympy.Rational(value) for value in vector] for vector in basis]
    target_rat = [sympy.Rational(float(value)) for value in target]
    size = len(basis_rows)
    gram = sympy.zeros(size, size)
    rhs = sympy.zeros(size, 1)
    for i in range(size):
        for j in range(size):
            gram[i, j] = sum(basis_rows[i][k] * basis_rows[j][k] for k in range(n))
        rhs[i, 0] = sum(basis_rows[i][k] * target_rat[k] for k in range(n))
    try:
        coefficients = gram.LUsolve(rhs)
    except (NonInvertibleMatrixError, ValueError):
        coefficients = sympy.Matrix([1] + [0] * (size - 1))
    combination = [sympy.Integer(0)] * n
    for coefficient, vector in zip(coefficients, basis_rows):
        for k in range(n):
            combination[k] += coefficient * vector[k]
    return combination


def _complete(matrix, degree: int, mode: str, numeric_other, return_diagnostics: bool):
    """Shared implementation of the two exact completion directions."""
    start = time.perf_counter()
    mat = _as_sympy_matrix(matrix)
    if mode not in ("second", "first"):
        raise ValueError("mode must be 'second' or 'first'")
    diagnostics: dict = {"mode": mode, "degree": degree}
    try:
        entry_degree = matrix_degree(mat)
    except sympy.PolynomialError as exc:  # pragma: no cover - defensive
        diagnostics["reason"] = f"matrix is not polynomial in x, y: {exc}"
        return None, diagnostics
    diagnostics["matrix_degree"] = entry_degree
    if entry_degree > degree:
        diagnostics["reason"] = (
            f"matrix degree {entry_degree} exceeds requested degree {degree}"
        )
        return None, diagnostics
    tensor = bilinear_tensor(degree)
    n = tensor.shape[0]
    try:
        integer_matrix = _integer_coefficient_vector(mat, degree)
    except ValueError as exc:
        diagnostics["reason"] = str(exc)
        diagnostics["runtime_seconds"] = time.perf_counter() - start
        return None, diagnostics
    if mode == "second":
        # L[r, k] = sum_j theta_x[j] C[j, k, r]
        operator = np.einsum("j,jkr->rk", integer_matrix, tensor)
    else:
        # M[r, j] = sum_k theta_y[k] C[j, k, r]
        operator = np.einsum("k,jkr->rj", integer_matrix, tensor)
    operator_matrix = sympy.Matrix(operator.tolist())
    diagnostics["operator_shape"] = (operator_matrix.rows, operator_matrix.cols)
    basis = operator_matrix.nullspace()
    diagnostics["nullspace_dimension"] = len(basis)
    if not basis:
        diagnostics["reason"] = "trivial nullspace: no admissible matrix exists"
        diagnostics["runtime_seconds"] = time.perf_counter() - start
        return None, diagnostics
    combination = _choose_nullspace_combination(basis, numeric_other)
    solved = canonical_primitive_matrix(
        matrix_from_coefficient_vector(combination, degree), degree
    )
    other = mat
    if mode == "second":
        verified = verify_conservative(other, solved)
    else:
        verified = verify_conservative(solved, other)
    diagnostics["verified"] = bool(verified)
    diagnostics["runtime_seconds"] = time.perf_counter() - start
    if not verified:
        diagnostics["reason"] = "exact verification of the completed matrix failed"
        return None, diagnostics
    return solved, diagnostics


def complete_second_matrix(
    mx_sym,
    degree: int,
    numeric_my: np.ndarray | None = None,
    *,
    return_diagnostics: bool = False,
):
    """Exactly complete a rational second matrix ``MY`` from a rational ``MX``.

    Returns a canonical primitive integer sympy matrix (defined up to the
    ``MY -> b*MY`` gauge), or ``None`` when no admissible ``MY`` exists.  With
    ``return_diagnostics=True`` returns ``(matrix_or_none, diagnostics)``.
    """
    solved, diagnostics = _complete(
        mx_sym, degree, "second", numeric_my, return_diagnostics
    )
    if return_diagnostics:
        return solved, diagnostics
    return solved


def complete_first_matrix(
    my_sym,
    degree: int,
    numeric_mx: np.ndarray | None = None,
    *,
    return_diagnostics: bool = False,
):
    """Exactly complete a rational first matrix ``MX`` from a rational ``MY``.

    Symmetric counterpart of :func:`complete_second_matrix`; this is the
    "rationalise MY first" fallback path of the search pipeline.
    """
    solved, diagnostics = _complete(
        my_sym, degree, "first", numeric_mx, return_diagnostics
    )
    if return_diagnostics:
        return solved, diagnostics
    return solved


# --------------------------------------------------------------------------- #
# triviality / non-degeneracy checks
# --------------------------------------------------------------------------- #
def detect_pure_gauge(
    matrix_x, matrix_y, max_s_degree: int | None = None
) -> dict:
    """Detect an obvious pure-gauge (coboundary) field.

    A field is pure gauge when some polynomial 2x2 matrix ``S`` with constant
    non-zero determinant satisfies

        MX = S(x,y)^-1 * S(x+1,y),      MY = S(x,y)^-1 * S(x,y+1),

    which makes it mathematically trivial.  For a bounded ``S``-degree ``D`` the
    two identities ``S*MX = S(x+1,y)`` and ``S*MY = S(x,y+1)`` are *linear* in the
    coefficients of ``S``, so detection is exact: build the linear system over
    ``QQ``, compute its rational nullspace and look for a combination whose
    determinant is a non-zero constant.  Returns ``{'detected': bool, ...}``.
    ``S`` of degree larger than ``max_s_degree`` is not searched (documented
    limitation).
    """
    mat_x = _as_sympy_matrix(matrix_x)
    mat_y = _as_sympy_matrix(matrix_y)
    degree = max(matrix_degree(mat_x), matrix_degree(mat_y))
    if degree > 3:
        return {
            "detected": False,
            "reason": f"degree {degree} too large for pure-gauge detection",
        }
    limit = degree if max_s_degree is None else max_s_degree
    for s_degree in range(0, limit + 1):
        monos_s = monomials_upto(s_degree)
        n_columns = 4 * len(monos_s)
        total_degree = s_degree + degree
        out_monos = monomials_upto(total_degree)
        out_index = {m: k for k, m in enumerate(out_monos)}
        n_entries = 4 * len(out_monos)  # rows per identity
        rows: list[list[sympy.Rational]] = [
            [sympy.Integer(0)] * n_columns for _ in range(2 * n_entries)
        ]

        def add_polynomial(row_offset: int, expression, column: int) -> None:
            expression = sympy.expand(expression)
            if expression == 0:
                return
            poly = sympy.Poly(expression, _X, _Y)
            for monom, coeff in poly.terms():
                rows[row_offset + out_index[monom]][column] += sympy.Rational(coeff)

        nmon_s = len(monos_s)
        for position in range(4):
            row_index, column_index = divmod(position, 2)
            column = position * nmon_s + 0  # base index of this position
            for k, (i, j) in enumerate(monos_s):
                monomial = _X**i * _Y**j
                monomial_x = monomial.subs({_X: _X + 1}, simultaneous=True)
                monomial_y = monomial.subs({_Y: _Y + 1}, simultaneous=True)
                column = position * nmon_s + k
                # linear terms S * MX and S * MY
                for target_column in range(2):
                    base = (row_index * 2 + target_column) * len(out_monos)
                    add_polynomial(
                        base,
                        monomial * mat_x[column_index, target_column],
                        column,
                    )
                    add_polynomial(
                        n_entries + base,
                        monomial * mat_y[column_index, target_column],
                        column,
                    )
                # shifted terms -S(x+1,y) and -S(x,y+1) (only in entry (a, b))
                diagonal_base = (row_index * 2 + column_index) * len(out_monos)
                add_polynomial(diagonal_base, -monomial_x, column)
                add_polynomial(n_entries + diagonal_base, -monomial_y, column)
        if all(all(value == 0 for value in row) for row in rows):
            continue  # no equations at this degree; only possible for degenerate fields
        system = sympy.Matrix(rows)
        basis = system.nullspace()
        if not basis:
            continue
        candidates: list[list[sympy.Rational]] = []
        candidates.extend([list(vector) for vector in basis])
        if len(basis) > 1:
            # The homogeneous system is closed under left multiplication of S by
            # constant invertible matrices, so a generic rational combination of
            # the nullspace basis has a constant (usually non-zero) determinant.
            combinations = [[sympy.Integer(1)] * len(basis)]
            generator = np.random.default_rng(0)
            for _ in range(12):
                coefficients = generator.integers(-2, 3, size=len(basis))
                if not np.any(coefficients):
                    continue
                combinations.append([sympy.Integer(int(value)) for value in coefficients])
            for coefficients in combinations:
                combined = [sympy.Integer(0)] * n_columns
                for coefficient, vector in zip(coefficients, basis):
                    for index in range(n_columns):
                        combined[index] += coefficient * vector[index]
                candidates.append(combined)
        for vector in candidates:
            s_matrix = matrix_from_coefficient_vector(
                [sympy.Rational(value) for value in vector], s_degree
            )
            determinant = sympy.expand(s_matrix.det())
            if determinant == 0:
                continue
            if sympy.Poly(determinant, _X, _Y).total_degree() != 0:
                continue
            return {
                "detected": True,
                "s_degree": s_degree,
                "determinant": determinant,
                "gauge_matrix": s_matrix,
                "nullspace_dimension": len(basis),
                "reason": "polynomial S with constant non-zero determinant found",
            }
    return {
        "detected": False,
        "reason": f"no pure-gauge S of degree <= {limit} with constant determinant",
    }


def nondegeneracy_checks(matrix_x, matrix_y) -> dict:
    """Structural checks that a found field is not obviously trivial.

    The returned dictionary contains at least ``both_nonzero``,
    ``not_both_constant``, ``det_mx_nonzero``, ``det_my_nonzero``, an explicit
    ``degenerate`` boolean with ``reasons``, and a heuristic ``pure_gauge`` /
    ``trivial`` flag from :func:`detect_pure_gauge`.

    Known limitation: *gauge equivalence to a published field is not decided
    here*.  A field may be rational, non-degenerate and still gauge-equivalent
    to one of the four published fixtures (this is exactly what the degree-1
    experiment finds).  Deciding that requires solving a separate conjugacy
    problem.  Pure-gauge (coboundary) fields are detected in the obvious bounded
    cases, not in general.
    """
    mat_x = _as_sympy_matrix(matrix_x)
    mat_y = _as_sympy_matrix(matrix_y)
    reasons: list[str] = []
    mx_nonzero = not _is_zero_matrix(mat_x)
    my_nonzero = not _is_zero_matrix(mat_y)
    both_nonzero = mx_nonzero and my_nonzero
    degree_x = matrix_degree(mat_x)
    degree_y = matrix_degree(mat_y)
    both_constant = degree_x == 0 and degree_y == 0
    det_x = sympy.expand(mat_x.det())
    det_y = sympy.expand(mat_y.det())
    det_x_zero = det_x == 0
    det_y_zero = det_y == 0
    if not mx_nonzero:
        reasons.append("MX is the zero matrix")
    if not my_nonzero:
        reasons.append("MY is the zero matrix")
    if both_constant:
        reasons.append("both matrices are constant")
    if det_x_zero:
        reasons.append("det(MX) is identically zero")
    if det_y_zero:
        reasons.append("det(MY) is identically zero")
    pure_gauge = detect_pure_gauge(mat_x, mat_y)
    trivial_reasons: list[str] = []
    if pure_gauge.get("detected"):
        trivial_reasons.append(
            "pure-gauge (coboundary) field: polynomial S with constant "
            f"determinant {pure_gauge.get('determinant')} found"
        )
    if both_constant:
        trivial_reasons.append("both matrices are constant")
    degenerate = bool(reasons)
    return {
        "mx_nonzero": mx_nonzero,
        "my_nonzero": my_nonzero,
        "both_nonzero": both_nonzero,
        "not_both_constant": not both_constant,
        "both_constant": both_constant,
        "mx_degree": degree_x,
        "my_degree": degree_y,
        "det_mx": det_x,
        "det_my": det_y,
        "det_mx_nonzero": not det_x_zero,
        "det_my_nonzero": not det_y_zero,
        "det_mx_identically_zero": det_x_zero,
        "det_my_identically_zero": det_y_zero,
        "degenerate": degenerate,
        "reasons": reasons,
        "pure_gauge": bool(pure_gauge.get("detected")),
        "pure_gauge_details": pure_gauge,
        "trivial": bool(trivial_reasons),
        "trivial_reasons": trivial_reasons,
    }
