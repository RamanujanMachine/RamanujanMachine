"""Numerical optimization stage: Levenberg--Marquardt on a product of spheres.

The CMF condition is homogeneous of degree two in the pair ``(MX, MY)``: for any
non-zero constants ``a, b`` the pair ``(a*MX, b*MY)`` is again a solution iff
``(MX, MY)`` is, with residual scaled by ``a*b``.  Minimizing ``||R||^2`` without
a constraint therefore has the trivial infimum ``0`` at ``MX = MY = 0``.  We
remove this scaling gauge by constraining the coefficient vectors

    ||theta_x|| = ||theta_y|| = 1        (product of two unit spheres),

because any exact solution can be rescaled to satisfy the constraints (and the
residual is still exactly zero after rescaling).  This is the normalization
used throughout; the optional largest-coefficient anchoring of
:func:`fix_gauges` is a *separate* gauge choice used only to prepare the
rational reconstruction stage.

The sphere-constrained LM used by :func:`minimize_residual` is a *projected*
(riemannian) LM: each Gauss--Newton step is computed in the tangent space of the
product of spheres and retracted by normalizing the two blocks.  The generic
unconstrained :func:`levenberg_marquardt` is exposed as a small dependency-free
implementation (normal equations solved with ``numpy.linalg.lstsq`` and adaptive
damping) and is used for the constrained problem through the tangent-space
parameterisation assembled in :func:`minimize_residual`.
"""

from __future__ import annotations

import time
from typing import Callable, Sequence

import numpy as np

from .polymatrix import monomials_upto
from .residual import residual_and_jacobian

__all__ = [
    "levenberg_marquardt",
    "tangent_basis",
    "normalize_pair",
    "minimize_residual",
    "multi_start_search",
    "fix_gauges",
    "embed_theta",
]


# --------------------------------------------------------------------------- #
# generic Levenberg--Marquardt
# --------------------------------------------------------------------------- #
def levenberg_marquardt(
    fun: Callable[[np.ndarray], np.ndarray],
    jac: Callable[[np.ndarray], np.ndarray],
    theta0,
    *,
    max_iter: int = 100,
    tol: float = 1e-12,
    step_tol: float | None = None,
    lam0: float = 1e-2,
    max_damping: float = 1e12,
    max_damping_steps: int = 40,
) -> tuple[np.ndarray, float, dict]:
    """Small dependency-free Levenberg--Marquardt least-squares solver.

    Minimizes ``0.5 * ||fun(theta)||^2`` starting from ``theta0``.  The linear
    system ``(J^T J + lam*I) d = -J^T r`` is solved with
    ``numpy.linalg.lstsq`` (robust for rank-deficient Jacobians); the damping
    parameter is adapted multiplicatively on accepted/rejected steps.

    Returns ``(theta, objective, info)`` with ``objective = ||fun(theta)||^2``
    and ``info`` containing ``iterations``, ``damping``, ``converged`` and the
    objective history.
    """
    theta = np.array(theta0, dtype=float)
    residual = np.asarray(fun(theta), dtype=float)
    objective = float(residual @ residual)
    lam = float(lam0)
    if step_tol is None:
        step_tol = tol
    history = [objective]
    converged = objective <= tol * tol
    iterations = 0
    for iterations in range(1, max_iter + 1):
        jacobian = np.asarray(jac(theta), dtype=float)
        if jacobian.ndim != 2 or jacobian.shape[1] != theta.size:
            raise ValueError(
                f"Jacobian has shape {jacobian.shape}, expected (*, {theta.size})"
            )
        gradient = jacobian.T @ residual
        if not np.all(np.isfinite(jacobian)) or not np.all(np.isfinite(gradient)):
            break
        normal = jacobian.T @ jacobian
        accepted = False
        step = np.zeros_like(theta)
        for _ in range(max_damping_steps):
            try:
                step = np.linalg.lstsq(
                    normal + lam * np.eye(theta.size), -gradient, rcond=None
                )[0]
            except np.linalg.LinAlgError:  # pragma: no cover - extremely rare
                step = None
            if step is None or not np.all(np.isfinite(step)):
                lam = min(lam * 10.0, max_damping)
                continue
            candidate = theta + step
            candidate_residual = np.asarray(fun(candidate), dtype=float)
            candidate_objective = float(candidate_residual @ candidate_residual)
            if np.isfinite(candidate_objective) and candidate_objective < objective:
                theta = candidate
                residual = candidate_residual
                objective = candidate_objective
                lam = max(lam / 3.0, 1e-12)
                accepted = True
                break
            lam = min(lam * 10.0, max_damping)
        history.append(objective)
        if objective <= tol * tol:
            converged = True
            break
        if not accepted:
            break
        if accepted and np.linalg.norm(step) <= step_tol * (1.0 + np.linalg.norm(theta)):
            converged = True
            break
        if lam >= max_damping:
            break
    info = {
        "iterations": iterations,
        "damping": lam,
        "converged": converged,
        "history": history,
    }
    return theta, objective, info


# --------------------------------------------------------------------------- #
# sphere geometry helpers
# --------------------------------------------------------------------------- #
def tangent_basis(unit_vector: np.ndarray) -> np.ndarray:
    """Orthonormal basis of the tangent space ``u^perp`` (shape ``(n, n-1)``)."""
    u = np.asarray(unit_vector, dtype=float)
    n = u.size
    if n <= 1:
        return np.zeros((n, 0))
    _, _, vt = np.linalg.svd(u.reshape(1, n))
    return vt[1:].T.copy()


def normalize_pair(theta_x: np.ndarray, theta_y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Project a coefficient pair onto the product of unit spheres."""
    tx = np.asarray(theta_x, dtype=float)
    ty = np.asarray(theta_y, dtype=float)
    nx = np.linalg.norm(tx)
    ny = np.linalg.norm(ty)
    if nx == 0.0 or ny == 0.0:
        raise ValueError("cannot normalize a zero coefficient block")
    return tx / nx, ty / ny


def _deflation_terms(
    theta: np.ndarray, repel_from: Sequence[np.ndarray], weight: float
) -> tuple[np.ndarray, np.ndarray]:
    """Residual-like repulsion rows ``sqrt(w)/(||theta-p||+delta)``."""
    values = []
    gradients = []
    for point in repel_from:
        point = np.asarray(point, dtype=float)
        diff = theta - point
        distance = float(np.linalg.norm(diff))
        denominator = distance + 1e-9
        root_weight = float(np.sqrt(weight))
        values.append(root_weight / denominator)
        gradients.append(-root_weight * diff / (distance * denominator**2 + 1e-300))
    return np.asarray(values, dtype=float), np.asarray(gradients, dtype=float)


# --------------------------------------------------------------------------- #
# sphere-constrained minimisation of the CMF residual
# --------------------------------------------------------------------------- #
def minimize_residual(
    degree: int,
    theta_x0: np.ndarray,
    theta_y0: np.ndarray,
    *,
    max_iter: int = 200,
    tol: float = 1e-10,
    step_tol: float = 1e-13,
    lam0: float = 1e-2,
    max_damping: float = 1e12,
    repel_from: Sequence[np.ndarray] | None = None,
    deflation_weight: float = 1.0,
) -> dict:
    """Minimize ``||R(theta)||`` over ``||theta_x|| = ||theta_y|| = 1``.

    Projected Levenberg--Marquardt on the product of two spheres (Gauss--Newton
    steps in the tangent space, normalized retraction).  If ``repel_from`` is
    given, a distance penalty is added to the objective to implement deflation
    (finding a solution away from already discovered ones).
    """
    tx, ty = normalize_pair(theta_x0, theta_y0)
    n = tx.size
    residual, jx, jy = residual_and_jacobian(tx, ty, degree)
    physical = float(residual @ residual)
    objective = physical
    lam = float(lam0)
    converged = False
    iterations = 0
    for iterations in range(1, max_iter + 1):
        residual, jx, jy = residual_and_jacobian(tx, ty, degree)
        physical = float(residual @ residual)
        if np.sqrt(physical) <= tol:
            converged = True
            break
        zx = tangent_basis(tx)
        zy = tangent_basis(ty)
        jacobian = np.hstack([jx @ zx, jy @ zy])
        if repel_from:
            extra_values, extra_full = _deflation_terms(
                np.concatenate([tx, ty]), repel_from, deflation_weight
            )
            extra_projected = np.hstack(
                [extra_full[:, :n] @ zx, extra_full[:, n:] @ zy]
            )
            residual_aug = np.concatenate([residual, extra_values])
            jacobian_aug = np.vstack([jacobian, extra_projected])
        else:
            residual_aug = residual
            jacobian_aug = jacobian
        objective = float(residual_aug @ residual_aug)
        gradient = jacobian_aug.T @ residual_aug
        normal = jacobian_aug.T @ jacobian_aug
        accepted = False
        step = np.zeros((zx.shape[1] + zy.shape[1],))
        for _ in range(40):
            try:
                step = np.linalg.lstsq(
                    normal + lam * np.eye(step.size), -gradient, rcond=None
                )[0]
            except np.linalg.LinAlgError:  # pragma: no cover
                step = None
            if step is None or not np.all(np.isfinite(step)):
                lam = min(lam * 10.0, max_damping)
                continue
            candidate_x = tx + zx @ step[: zx.shape[1]]
            candidate_y = ty + zy @ step[zx.shape[1] :]
            try:
                candidate_x, candidate_y = normalize_pair(candidate_x, candidate_y)
            except ValueError:  # pragma: no cover - step cannot vanish in practice
                lam = min(lam * 10.0, max_damping)
                continue
            candidate_residual, _, _ = residual_and_jacobian(
                candidate_x, candidate_y, degree
            )
            candidate_physical = float(candidate_residual @ candidate_residual)
            if repel_from:
                extra_values, _ = _deflation_terms(
                    np.concatenate([candidate_x, candidate_y]),
                    repel_from,
                    deflation_weight,
                )
                candidate_objective = candidate_physical + float(extra_values @ extra_values)
            else:
                candidate_objective = candidate_physical
            if np.isfinite(candidate_objective) and candidate_objective < objective:
                tx, ty = candidate_x, candidate_y
                residual = candidate_residual
                physical = candidate_physical
                objective = candidate_objective
                lam = max(lam / 3.0, 1e-12)
                accepted = True
                break
            lam = min(lam * 10.0, max_damping)
        if not accepted:
            break
        if np.sqrt(physical) <= tol:
            converged = True
            break
        if np.linalg.norm(step) <= step_tol * (
            1.0 + np.linalg.norm(tx) + np.linalg.norm(ty)
        ):
            break  # converged to a local minimum of the objective
        if lam >= max_damping:
            break
    return {
        "theta_x": np.array(tx, dtype=float),
        "theta_y": np.array(ty, dtype=float),
        "residual_norm": float(np.sqrt(physical)),
        "objective": float(objective),
        "iterations": iterations,
        "converged": converged,
    }


# --------------------------------------------------------------------------- #
# multi-start driver
# --------------------------------------------------------------------------- #
def embed_theta(theta: np.ndarray, degree_from: int, degree_to: int) -> np.ndarray:
    """Embed a degree-``degree_from`` coefficient vector into degree ``degree_to``."""
    if degree_to < degree_from:
        raise ValueError("cannot embed into a lower degree")
    if degree_to == degree_from:
        return np.array(theta, dtype=float)
    monos_from = monomials_upto(degree_from)
    monos_to = monomials_upto(degree_to)
    idx_to = {m: k for k, m in enumerate(monos_to)}
    nmon_from = len(monos_from)
    nmon_to = len(monos_to)
    out = np.zeros(4 * nmon_to, dtype=float)
    source = np.asarray(theta, dtype=float)
    for pos in range(4):
        for k, mono in enumerate(monos_from):
            out[pos * nmon_to + idx_to[mono]] = source[pos * nmon_from + k]
    return out


def fix_gauges(
    theta_x: np.ndarray, theta_y: np.ndarray, degree: int
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Largest-coefficient anchoring, used to prepare rational reconstruction.

    Each block is scaled independently so that its largest-absolute-value
    coefficient becomes exactly ``+1`` (the sign of that coefficient is fixed as
    well, which makes the anchoring invariant under ``MX -> -MX``).  This is a
    legitimate gauge choice (``MX -> a*MX``, ``MY -> b*MY``) and removes the
    global scale so that PSLQ sees O(1) numbers.  It does not break the
    published ``e`` fixture: its coefficients are ``0`` or ``+-1`` in ``MX`` and
    ``0, +-1, -2`` in ``MY``, so the anchored matrices remain exactly rational
    and canonicalisation of the rational reconstruction is scale invariant.
    """
    tx = np.array(theta_x, dtype=float)
    ty = np.array(theta_y, dtype=float)
    scale_x = float(np.max(np.abs(tx)))
    scale_y = float(np.max(np.abs(ty)))
    if scale_x == 0.0 or scale_y == 0.0:
        raise ValueError("cannot gauge-fix a zero coefficient block")
    anchor_x = int(np.argmax(np.abs(tx)))
    anchor_y = int(np.argmax(np.abs(ty)))
    sign_x = 1.0 if tx[anchor_x] >= 0 else -1.0
    sign_y = 1.0 if ty[anchor_y] >= 0 else -1.0
    tx = tx / (scale_x * sign_x)
    ty = ty / (scale_y * sign_y)
    info = {
        "scale_x": scale_x * sign_x,
        "scale_y": scale_y * sign_y,
        "anchor_x": anchor_x,
        "anchor_y": anchor_y,
    }
    return tx, ty, info


def multi_start_search(
    degree: int,
    restarts: int = 50,
    seed: int = 0,
    *,
    curriculum: bool = False,
    deflation: bool = False,
    initial: Sequence[tuple[np.ndarray, np.ndarray]] | None = None,
    max_iter: int = 200,
    tol: float = 1e-10,
    deadline: float | None = None,
    verbose: bool = False,
) -> list[dict]:
    """Random multi-start sphere-constrained search.

    Deterministic in ``seed`` (``numpy.random.default_rng(seed)``).  Returns
    candidates sorted by residual norm.  ``curriculum=True`` additionally solves
    the problem at ``degree - 1`` first and embeds the best solution into
    ``degree`` as one extra start.  ``deflation=True`` adds a distance penalty
    so later restarts tend to converge to *different* solutions.
    """
    if degree < 0:
        raise ValueError(f"degree must be >= 0, got {degree}")
    nmon = len(monomials_upto(degree))
    n = 4 * nmon
    rng = np.random.default_rng(seed)
    starts: list[tuple[np.ndarray, np.ndarray]] = []
    if initial is not None:
        for theta_x0, theta_y0 in initial:
            starts.append(
                (np.array(theta_x0, dtype=float), np.array(theta_y0, dtype=float))
            )
    if curriculum and degree > 0:
        sub_restarts = max(1, restarts // 10)
        sub_results = multi_start_search(
            degree - 1,
            restarts=sub_restarts,
            seed=seed,
            curriculum=False,
            deflation=False,
            max_iter=max_iter,
            tol=tol,
            deadline=deadline,
            verbose=False,
        )
        if sub_results:
            best = sub_results[0]
            starts.append(
                (
                    embed_theta(best["theta_x"], degree - 1, degree),
                    embed_theta(best["theta_y"], degree - 1, degree),
                )
            )
    for _ in range(restarts):
        starts.append((rng.standard_normal(n), rng.standard_normal(n)))

    results: list[dict] = []
    found: list[np.ndarray] = []
    for index, (start_x, start_y) in enumerate(starts):
        if deadline is not None and time.monotonic() > deadline:
            if verbose:
                print(f"[multi_start_search] deadline reached after {index} starts")
            break
        try:
            fit = minimize_residual(
                degree,
                start_x,
                start_y,
                max_iter=max_iter,
                tol=tol,
                repel_from=found if deflation else None,
            )
        except ValueError:  # degenerate start (e.g. zero vector), skip
            continue
        fit["start_index"] = index
        results.append(fit)
        if deflation and fit["residual_norm"] <= max(1e-8, tol):
            found.append(np.concatenate([fit["theta_x"], fit["theta_y"]]))
        if verbose:
            print(
                f"[multi_start_search] restart {index:4d}: residual "
                f"{fit['residual_norm']:.3e}"
            )
    results.sort(key=lambda item: item["residual_norm"])
    return results
