"""Conservative matrix fields (CMF): numerical search and exact certification.

A conservative matrix field of degree ``d`` is a pair ``(MX, MY)`` of 2x2
matrices with bivariate polynomial entries of total degree ``<= d`` satisfying

    MX(x, y) * MY(x + 1, y) == MY(x, y) * MX(x, y + 1)      for all x, y.

The package implements the three-stage algorithm proposed in the GitHub issue:

1. numerical optimisation of the polynomial residual with gauge / sphere
   normalisation and an analytic Jacobian (:mod:`ramanujan.cmf.optimize`);
2. rational reconstruction with PSLQ / continued fractions
   (:mod:`ramanujan.cmf.rationalize`);
3. analytic nullspace completion of the missing matrix and exact symbolic
   verification (:mod:`ramanujan.cmf.exact`).

``find_conservative_field`` ties the stages together and only ever returns a
field that passed exact symbolic verification.  The four published fields
(``e``, ``pi``, ``zeta(2)``, ``zeta(3)``) live in
:mod:`ramanujan.cmf.known_fields`.

Typical use::

    from ramanujan.cmf import find_conservative_field

    result = find_conservative_field(degree=1, restarts=50, seed=0)
    if result is not None:
        print(result.mx, result.my, result.method)
"""

from __future__ import annotations

from .exact import (
    complete_first_matrix,
    complete_second_matrix,
    detect_pure_gauge,
    gauge_equivalence_search,
    matrix_degree,
    nondegeneracy_checks,
    proportional_ratio,
    verify_conservative,
)
from .known_fields import KNOWN_FIELDS, get_known_field, verify_known_fields
from .optimize import (
    embed_theta,
    fix_gauges,
    levenberg_marquardt,
    minimize_residual,
    multi_start_search,
    tangent_basis,
)
from .polymatrix import PolyMatrix, monomials_upto
from .rationalize import (
    canonical_primitive_form,
    canonical_primitive_matrix,
    matrix_from_coefficient_vector,
    rationalize_matrix,
    rationalize_vector,
)
from .residual import (
    bilinear_tensor,
    build_first_matrix_operator,
    build_linear_operator,
    conservative_residual,
    polymatrices_from_theta,
    residual_and_jacobian,
)
from .search import CMFResult, exact_ansatz_search, find_conservative_field

__all__ = [
    "PolyMatrix",
    "monomials_upto",
    "bilinear_tensor",
    "conservative_residual",
    "residual_and_jacobian",
    "polymatrices_from_theta",
    "build_linear_operator",
    "build_first_matrix_operator",
    "levenberg_marquardt",
    "tangent_basis",
    "minimize_residual",
    "multi_start_search",
    "fix_gauges",
    "embed_theta",
    "rationalize_vector",
    "rationalize_matrix",
    "canonical_primitive_form",
    "canonical_primitive_matrix",
    "matrix_from_coefficient_vector",
    "verify_conservative",
    "complete_second_matrix",
    "complete_first_matrix",
    "nondegeneracy_checks",
    "detect_pure_gauge",
    "proportional_ratio",
    "gauge_equivalence_search",
    "matrix_degree",
    "KNOWN_FIELDS",
    "get_known_field",
    "verify_known_fields",
    "CMFResult",
    "exact_ansatz_search",
    "find_conservative_field",
]
