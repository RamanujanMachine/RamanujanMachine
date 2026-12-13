"""The four published conservative matrix fields, used as fixtures.

All four pairs were cross-checked symbolically against the defining condition

    MX(x, y) * MY(x + 1, y) == MY(x, y) * MX(x, y + 1)

with sympy; they are the fields published at
https://ramanujanmachine.com/discovered-conservative-matrix-fields/
(constants ``e``, ``pi``, ``zeta(2)`` and ``zeta(3)``).
The ``zeta(2)`` field has rational (non-integer) coefficients.
"""

from __future__ import annotations

import time

import numpy as np
import sympy

__all__ = [
    "KNOWN_FIELDS",
    "get_known_field",
    "verify_known_fields",
    "x",
    "y",
]

x, y = sympy.symbols("x y")

KNOWN_FIELDS: list[dict] = [
    {
        "name": "e",
        "degree": 1,
        "constant": "e",
        "mx": sympy.Matrix([[0, x + 1], [1, -(x + y + 1)]]),
        "my": sympy.Matrix([[-1, x + 1], [1, -(x + y + 2)]]),
    },
    {
        "name": "pi",
        "degree": 2,
        "constant": "pi",
        "mx": sympy.Matrix([[0, -(2 * x + 1) * x], [1, y + 3 * x + 2]]),
        "my": sympy.Matrix([[y - x, -(2 * x + 1) * x], [1, 2 * x + 2 * y + 1]]),
    },
    {
        "name": "zeta(2)",
        "degree": 2,
        "constant": "zeta(2) = pi^2/6",
        "mx": sympy.Matrix(
            [
                [0, -x**2],
                [(x + 1) ** 2, x**2 + (x + 1) ** 2 + y * (y - 1)],
            ]
        ),
        "my": sympy.Matrix(
            [
                [-x**2 + x * y - y**2 / 2, -x**2],
                [x**2, x**2 + x * y + y**2 / 2],
            ]
        ),
    },
    {
        "name": "zeta(3)",
        "degree": 6,
        "constant": "zeta(3)",
        "mx": sympy.Matrix(
            [
                [0, -x**6],
                [1, x**3 + (x + 1) ** 3 + 2 * y * (y - 1) * (2 * x + 1)],
            ]
        ),
        "my": sympy.Matrix(
            [
                [-(x - y) * (x**2 - x * y + y**2), -x**6],
                [1, (x + y) * (x**2 + x * y + y**2)],
            ]
        ),
    },
]


def get_known_field(name: str) -> dict:
    """Return the fixture dictionary for ``name`` (``'e'``, ``'pi'``, ...)."""
    for field in KNOWN_FIELDS:
        if field["name"] == name:
            return field
    available = ", ".join(field["name"] for field in KNOWN_FIELDS)
    raise KeyError(f"unknown field {name!r}; available: {available}")


def verify_known_fields() -> list[dict]:
    """Verify the four published fixtures exactly (used by ``--verify-known``)."""
    from .exact import verify_conservative
    from .polymatrix import PolyMatrix
    from .residual import conservative_residual

    results = []
    for field in KNOWN_FIELDS:
        start = time.perf_counter()
        verified = verify_conservative(field["mx"], field["my"])
        runtime = time.perf_counter() - start
        numeric_residual = 0.0
        try:
            numeric_residual = float(
                np.linalg.norm(
                    conservative_residual(
                        PolyMatrix.from_sympy(field["mx"], degree=field["degree"]),
                        PolyMatrix.from_sympy(field["my"], degree=field["degree"]),
                    )
                )
            )
        except (ValueError, TypeError):  # pragma: no cover - defensive
            numeric_residual = float("nan")
        results.append(
            {
                "name": field["name"],
                "degree": field["degree"],
                "constant": field["constant"],
                "verified": bool(verified),
                "residual_norm": numeric_residual,
                "runtime_seconds": runtime,
            }
        )
    return results
