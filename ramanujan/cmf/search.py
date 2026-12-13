"""Three-stage conservative matrix field search pipeline.

The pipeline follows the GitHub issue exactly:

1. **numerical optimization** -- multi-start sphere-constrained Levenberg--
   Marquardt minimises the polynomial residual of the CMF condition
   (:mod:`ramanujan.cmf.optimize`);
2. **rational reconstruction** -- PSLQ recovers a rational candidate for one of
   the two matrices (:mod:`ramanujan.cmf.rationalize`);
3. **exact completion and verification** -- the second matrix is obtained from a
   rational nullspace and the pair is verified symbolically
   (:mod:`ramanujan.cmf.exact`).

If rationalising ``MX`` first fails, the pipeline retries with ``MY`` first
(rationalise ``MY``, complete ``MX``) and then once more with an increased
``max_denominator``.  If all four combinations fail, an optional *structured
exact fallback* (:func:`exact_ansatz_search`) enumerates a sparse rational
ansatz for ``MX`` in a companion-like gauge and solves the linear completion
system exactly; this is the structural trick that makes the degree-1
experiment succeed (see the package README).

Only the exact stage can accept a field; numerical residuals are recorded for
diagnostics but never count as success.
"""

from __future__ import annotations

import itertools
import time
from dataclasses import dataclass, field

import numpy as np
import sympy

from .exact import (
    complete_first_matrix,
    complete_second_matrix,
    matrix_degree,
    nondegeneracy_checks,
    verify_conservative,
)
from .known_fields import verify_known_fields
from .optimize import fix_gauges, multi_start_search
from .polymatrix import PolyMatrix, monomials_upto
from .rationalize import matrix_from_coefficient_vector, rationalize_matrix
from .residual import bilinear_tensor, conservative_residual, theta_from_matrix

__all__ = [
    "CMFResult",
    "find_conservative_field",
    "exact_ansatz_search",
    "verify_known_fields",
]


@dataclass
class CMFResult:
    """A verified conservative matrix field found by :func:`find_conservative_field`."""

    degree: int
    mx: sympy.Matrix
    my: sympy.Matrix
    residual_norm: float
    theta: np.ndarray
    diagnostics: dict = field(default_factory=dict)
    method: str = ""

    @property
    def verified(self) -> bool:
        return bool(self.diagnostics.get("verified", True))

    def summary(self) -> str:
        return (
            f"degree={self.degree} method={self.method} "
            f"numeric_residual={self.residual_norm:.3e} "
            f"exactly_verified={self.verified}"
        )


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _numeric_residual_of_pair(mx: sympy.Matrix, my: sympy.Matrix) -> float:
    """Norm of the polynomial residual of an exact pair, evaluated in float."""
    try:
        mx_pm = PolyMatrix.from_sympy(mx)
        my_pm = PolyMatrix.from_sympy(my)
        return float(np.linalg.norm(conservative_residual(mx_pm, my_pm)))
    except (ValueError, TypeError):  # pragma: no cover - defensive
        return float("nan")


def _flatten_pair(mx: sympy.Matrix, my: sympy.Matrix) -> np.ndarray:
    return np.concatenate(
        [theta_from_matrix(mx), theta_from_matrix(my)]
    )


def _summarize_rationalization(diagnostics: dict) -> dict:
    keys = (
        "reason",
        "scale",
        "scale_rational",
        "max_error",
        "relative_error",
        "reconstruction_error",
        "max_denominator_used",
        "methods",
        "failed_indices",
    )
    return {key: diagnostics.get(key) for key in keys if key in diagnostics}


def _summarize_completion(diagnostics: dict) -> dict:
    keys = (
        "reason",
        "mode",
        "nullspace_dimension",
        "operator_shape",
        "matrix_degree",
        "verified",
        "runtime_seconds",
    )
    return {key: diagnostics.get(key) for key in keys if key in diagnostics}


def _summarize_checks(checks: dict) -> dict:
    return {
        "degenerate": checks.get("degenerate"),
        "reasons": list(checks.get("reasons", [])),
        "det_mx": str(checks.get("det_mx")),
        "det_my": str(checks.get("det_my")),
        "pure_gauge": checks.get("pure_gauge"),
        "trivial": checks.get("trivial"),
        "trivial_reasons": list(checks.get("trivial_reasons", [])),
    }


def _try_rational_route(
    degree: int,
    theta_x: np.ndarray,
    theta_y: np.ndarray,
    max_denominator: int,
    order: str,
    tol: float,
) -> tuple[CMFResult | None, dict]:
    """One full rationalise -> complete -> verify attempt."""
    start = time.perf_counter()
    diagnostics: dict = {
        "order": order,
        "max_denominator": int(max_denominator),
        "tolerance": float(tol),
    }
    if order == "MX":
        matrix, rationalization = rationalize_matrix(
            theta_x, degree, max_denominator=max_denominator, tol=tol
        )
        diagnostics["rationalization"] = _summarize_rationalization(rationalization)
        if matrix is None:
            diagnostics["status"] = "rational reconstruction of MX failed"
            diagnostics["runtime_seconds"] = time.perf_counter() - start
            return None, diagnostics
        completed, completion = complete_second_matrix(
            matrix, degree, numeric_my=theta_y, return_diagnostics=True
        )
        diagnostics["completion"] = _summarize_completion(completion)
        if completed is None:
            diagnostics["status"] = "exact completion of MY failed"
            diagnostics["runtime_seconds"] = time.perf_counter() - start
            return None, diagnostics
        mx, my = matrix, completed
    elif order == "MY":
        matrix, rationalization = rationalize_matrix(
            theta_y, degree, max_denominator=max_denominator, tol=tol
        )
        diagnostics["rationalization"] = _summarize_rationalization(rationalization)
        if matrix is None:
            diagnostics["status"] = "rational reconstruction of MY failed"
            diagnostics["runtime_seconds"] = time.perf_counter() - start
            return None, diagnostics
        completed, completion = complete_first_matrix(
            matrix, degree, numeric_mx=theta_x, return_diagnostics=True
        )
        diagnostics["completion"] = _summarize_completion(completion)
        if completed is None:
            diagnostics["status"] = "exact completion of MX failed"
            diagnostics["runtime_seconds"] = time.perf_counter() - start
            return None, diagnostics
        mx, my = completed, matrix
    else:  # pragma: no cover - internal misuse
        raise ValueError(f"unknown rationalisation order {order!r}")

    verified = verify_conservative(mx, my)
    diagnostics["verified"] = bool(verified)
    if not verified:
        diagnostics["status"] = "exact symbolic verification failed"
        diagnostics["runtime_seconds"] = time.perf_counter() - start
        return None, diagnostics
    checks = nondegeneracy_checks(mx, my)
    diagnostics["nondegeneracy"] = _summarize_checks(checks)
    if checks["degenerate"]:
        diagnostics["status"] = "recovered a degenerate field"
        diagnostics["runtime_seconds"] = time.perf_counter() - start
        return None, diagnostics
    diagnostics["status"] = "success"
    diagnostics["runtime_seconds"] = time.perf_counter() - start
    residual_norm = _numeric_residual_of_pair(mx, my)
    result = CMFResult(
        degree=degree,
        mx=mx,
        my=my,
        residual_norm=residual_norm,
        theta=_flatten_pair(mx, my),
        diagnostics={"verified": True, "nondegeneracy": diagnostics["nondegeneracy"]},
        method=f"numeric+rationalize({order})+exact-completion+exact-verify",
    )
    return result, diagnostics


# --------------------------------------------------------------------------- #
# structured exact fallback
# --------------------------------------------------------------------------- #
def _ansatz_slots(degree: int) -> list[tuple[int, int, int, int]]:
    """Free coefficients of the sparse companion-gauge ansatz for ``MX``.

    The ansatz is the gauge shape shared by the published fields::

        MX = [[0, p(x)], [q(x), r(x, y)]]

    i.e. the (0,0) entry vanishes, the (0,1) and (1,0) entries depend on ``x``
    only and the (1,1) entry is a general total-degree-``degree`` polynomial.
    The slots list contains ``(row, column, i, j)`` for each free coefficient.
    """
    monos = monomials_upto(degree)
    slots: list[tuple[int, int, int, int]] = []
    for (i, j) in monos:
        if j == 0:
            slots.append((0, 1, i, j))
            slots.append((1, 0, i, j))
    for (i, j) in monos:
        slots.append((1, 1, i, j))
    return slots


def _rank_deficient_indices(
    candidate_matrix: np.ndarray, tensor: np.ndarray
) -> np.ndarray:
    """Indices of candidate ``MX`` coefficient vectors whose completion is singular."""
    # operator[b, k, r] = sum_j candidate[b, j] * C[j, k, r]
    operator = np.einsum("bj,jkr->bkr", candidate_matrix, tensor)
    operator = np.transpose(operator, (0, 2, 1))  # (batch, nres, n)
    singular = np.linalg.svd(operator.astype(np.float64), compute_uv=False)
    largest = singular[:, :1]
    rank = np.sum(singular > 1e-9 * largest, axis=1)
    return np.where(rank < operator.shape[2])[0]


def exact_ansatz_search(
    degree: int,
    max_coeff: int = 1,
    *,
    seed: int = 0,
    max_candidates: int = 300_000,
    chunk_size: int = 2000,
    deadline: float | None = None,
    return_diagnostics: bool = False,
):
    """Structural exact fallback: sparse rational ansatz + exact linear elimination.

    Enumerates the integer matrices ``MX`` of the companion-like ansatz shape
    described in :func:`_ansatz_slots` with coefficients in
    ``[-max_coeff, max_coeff]``, keeps the candidates for which the completion
    system ``L @ theta_y = 0`` is rank deficient (a fast batched SVD filter over
    the exact bilinear tensor), and for each survivor solves the nullspace
    **exactly** over ``QQ``, verifies the pair symbolically and applies the
    non-degeneracy checks.  The first verified matrix field is returned.

    Cheap filters are applied before the exact completion step: ``MX`` must be
    non-zero with non-zero determinant and must not be constant, and the
    completed ``MY`` must also be non-zero, non-constant with non-zero
    determinant.  (All four published fields have non-constant matrices with
    non-constant determinants; families with a constant matrix are the
    uninteresting gauge-trivial ones.)  This is what makes the fallback fast:
    only a handful of exact completions are run.

    This is an enumeration of a *structured*, gauge-inspired family -- it is
    not a blind search of all degree-``d`` CMFs.  It is the fallback that lets
    the degree-1 experiment recover a rational field (the first candidate
    returned is gauge-equivalent to the published ``e`` field; see the README).
    """
    start = time.perf_counter()
    slots = _ansatz_slots(degree)
    nmon = len(monomials_upto(degree))
    n = 4 * nmon
    tensor = bilinear_tensor(degree)
    mono_index = {m: k for k, m in enumerate(monomials_upto(degree))}
    values = list(range(-max_coeff, max_coeff + 1))
    total = len(values) ** len(slots)
    diagnostics: dict = {
        "description": (
            "sparse companion-gauge integer ansatz MX=[[0,p(x)],[q(x),r(x,y)]] "
            f"with coefficients in [-{max_coeff}, {max_coeff}] ({len(slots)} free "
            "coefficients) + exact nullspace completion + exact verification"
        ),
        "degree": degree,
        "max_coeff": max_coeff,
        "free_coefficients": len(slots),
        "candidates_total": total,
        "chunks_processed": 0,
        "candidates_scanned": 0,
        "rank_deficient_candidates": 0,
        "exact_completions": 0,
        "rejected": {
            "mx_degenerate": 0,
            "completion_failed": 0,
            "my_degenerate": 0,
            "nondegenerate_checks": 0,
        },
        "verified_candidates": 0,
    }
    if total > max_candidates:
        diagnostics["status"] = (
            f"ansatz enumeration too large ({total} > {max_candidates}); skipped"
        )
        diagnostics["runtime_seconds"] = time.perf_counter() - start
        if return_diagnostics:
            return None, diagnostics
        return None

    slot_columns = [
        (row * 2 + column) * nmon + mono_index[(i, j)]
        for (row, column, i, j) in slots
    ]
    iterator = itertools.product(values, repeat=len(slots))
    while True:
            if deadline is not None and time.monotonic() > deadline:
                diagnostics["status"] = "deadline reached during ansatz enumeration"
                break
            block = list(itertools.islice(iterator, chunk_size))
            if not block:
                diagnostics["status"] = "ansatz family exhausted: no verified field"
                break
            diagnostics["chunks_processed"] += 1
            diagnostics["candidates_scanned"] += len(block)
            candidate_matrix = np.zeros((len(block), n), dtype=np.int64)
            block_array = np.asarray(block, dtype=np.int64)
            for column, flat_index in enumerate(slot_columns):
                candidate_matrix[:, flat_index] = block_array[:, column]
            survivor_indices = _rank_deficient_indices(candidate_matrix, tensor)
            diagnostics["rank_deficient_candidates"] += int(survivor_indices.size)
            for index in survivor_indices:
                if deadline is not None and time.monotonic() > deadline:
                    diagnostics["status"] = "deadline reached during exact completion"
                    break
                coefficients = [int(value) for value in candidate_matrix[index]]
                mx = matrix_from_coefficient_vector(
                    [sympy.Integer(value) for value in coefficients], degree
                )
                if mx == sympy.zeros(2, 2) or matrix_degree(mx) == 0:
                    diagnostics["rejected"]["mx_degenerate"] += 1
                    continue
                if sympy.expand(mx.det()) == 0:
                    diagnostics["rejected"]["mx_degenerate"] += 1
                    continue
                diagnostics["exact_completions"] += 1
                my, completion = complete_second_matrix(
                    mx, degree, return_diagnostics=True
                )
                if my is None:
                    diagnostics["rejected"]["completion_failed"] += 1
                    continue
                if (
                    my == sympy.zeros(2, 2)
                    or matrix_degree(my) == 0
                    or sympy.expand(my.det()) == 0
                ):
                    diagnostics["rejected"]["my_degenerate"] += 1
                    continue
                checks = nondegeneracy_checks(mx, my)
                if checks["degenerate"]:
                    diagnostics["rejected"]["nondegenerate_checks"] += 1
                    continue
                diagnostics["verified_candidates"] += 1
                diagnostics["status"] = "success"
                diagnostics["runtime_seconds"] = time.perf_counter() - start
                diagnostics["candidates_tested"] = diagnostics["candidates_scanned"]
                diagnostics["recovered_mx"] = str(mx)
                diagnostics["completion"] = _summarize_completion(completion)
                diagnostics["nondegeneracy"] = _summarize_checks(checks)
                diagnostics["theta_ansatz"] = coefficients
                residual_norm = _numeric_residual_of_pair(mx, my)
                diagnostics["numeric_residual"] = residual_norm
                result = CMFResult(
                    degree=degree,
                    mx=mx,
                    my=my,
                    residual_norm=residual_norm,
                    theta=_flatten_pair(mx, my),
                    diagnostics={
                        "verified": True,
                        "nondegeneracy": diagnostics["nondegeneracy"],
                    },
                    method="structured-ansatz+exact-nullspace-completion+exact-verify",
                )
                if return_diagnostics:
                    return result, diagnostics
                return result
            if diagnostics.get("status") == "deadline reached during exact completion":
                break
    diagnostics.setdefault("status", "no verified field found in the ansatz family")
    diagnostics["runtime_seconds"] = time.perf_counter() - start
    if return_diagnostics:
        return None, diagnostics
    return None


# --------------------------------------------------------------------------- #
# main entry point
# --------------------------------------------------------------------------- #
def find_conservative_field(
    degree: int,
    restarts: int = 200,
    seed: int = 0,
    max_denominator: int = 10**6,
    tol: float = 1e-10,
    *,
    initial=None,
    curriculum: bool = False,
    deflation: bool = False,
    structured_fallback: bool = True,
    ansatz_max_coeff: int = 1,
    ansatz_max_candidates: int = 300_000,
    max_iter: int = 200,
    numeric_tol: float = 1e-11,
    deadline: float | None = None,
    verbose: bool = False,
    return_diagnostics: bool = False,
):
    """Search for a conservative matrix field of the given total degree.

    Parameters
    ----------
    degree:
        Total-degree bound ``d`` of the polynomial entries.
    restarts:
        Number of random numerical starts.
    seed:
        Seed for ``numpy.random.default_rng`` (deterministic behaviour).
    max_denominator, tol:
        Rational reconstruction bounds (``tol`` is relative to the largest
        coefficient magnitude).
    initial:
        Optional list of ``(theta_x, theta_y)`` starting coefficient vectors
        (used by the seeded end-to-end tests).
    curriculum, deflation:
        Optional numerical-search refinements (see
        :func:`ramanujan.cmf.optimize.multi_start_search`).
    structured_fallback:
        Enables :func:`exact_ansatz_search` after the standard pipeline fails.
    deadline:
        ``time.monotonic()`` value after which the search stops as soon as
        possible (used by the CLI ``--timeout``).
    return_diagnostics:
        When true, returns ``(result_or_none, diagnostics)``.

    Returns a :class:`CMFResult` (only after *exact* verification) or ``None``.
    """
    start = time.perf_counter()
    diagnostics: dict = {
        "degree": degree,
        "restarts": restarts,
        "seed": seed,
        "max_denominator": max_denominator,
        "rationalization_tolerance": tol,
        "numeric_stage": {},
        "rationalization_attempts": [],
        "structured_fallback": {},
        "timings": {},
    }
    candidates = multi_start_search(
        degree,
        restarts=restarts,
        seed=seed,
        curriculum=curriculum,
        deflation=deflation,
        initial=initial,
        max_iter=max_iter,
        tol=numeric_tol,
        deadline=deadline,
        verbose=verbose,
    )
    diagnostics["timings"]["numeric"] = time.perf_counter() - start
    diagnostics["numeric_stage"] = {
        "num_starts": len(candidates),
        "num_converged": int(
            sum(1 for candidate in candidates if candidate["residual_norm"] <= 1e-8)
        ),
        "best_residual_norm": (
            candidates[0]["residual_norm"] if candidates else None
        ),
        "best_start_index": candidates[0].get("start_index") if candidates else None,
    }
    if candidates:
        best = candidates[0]
        theta_x, theta_y, gauge = fix_gauges(
            best["theta_x"], best["theta_y"], degree
        )
        diagnostics["gauge"] = gauge
        attempts = [
            (max_denominator, "MX"),
            (max_denominator, "MY"),
            (max_denominator * 100, "MX"),
            (max_denominator * 100, "MY"),
        ]
        for attempt_denominator, order in attempts:
            if deadline is not None and time.monotonic() > deadline:
                diagnostics["status"] = "deadline reached"
                break
            result, attempt_diagnostics = _try_rational_route(
                degree,
                theta_x,
                theta_y,
                attempt_denominator,
                order,
                tol,
            )
            diagnostics["rationalization_attempts"].append(attempt_diagnostics)
            if verbose:
                print(
                    f"[find_conservative_field] attempt {order} "
                    f"(D={attempt_denominator}): {attempt_diagnostics.get('status')}"
                )
            if result is not None:
                result.diagnostics["numeric_stage"] = diagnostics["numeric_stage"]
                result.diagnostics["attempt"] = attempt_diagnostics
                diagnostics["status"] = "success"
                diagnostics["timings"]["total"] = time.perf_counter() - start
                result.diagnostics["timings"] = diagnostics["timings"]
                if return_diagnostics:
                    return result, diagnostics
                return result

    if structured_fallback:
        result, fallback_diagnostics = exact_ansatz_search(
            degree,
            max_coeff=ansatz_max_coeff,
            seed=seed,
            max_candidates=ansatz_max_candidates,
            deadline=deadline,
            return_diagnostics=True,
        )
        diagnostics["structured_fallback"] = fallback_diagnostics
        if result is not None:
            diagnostics["status"] = "success (structured exact fallback)"
            diagnostics["timings"]["total"] = time.perf_counter() - start
            result.diagnostics["timings"] = diagnostics["timings"]
            result.diagnostics["numeric_stage"] = diagnostics["numeric_stage"]
            result.diagnostics["rationalization_attempts"] = diagnostics[
                "rationalization_attempts"
            ]
            result.diagnostics["structured_fallback"] = fallback_diagnostics
            if return_diagnostics:
                return result, diagnostics
            return result
    diagnostics.setdefault("status", "no verified field found")
    diagnostics["timings"]["total"] = time.perf_counter() - start
    if return_diagnostics:
        return None, diagnostics
    return None
