#!/usr/bin/env python
"""Command line interface for the conservative matrix field search (issue #35).

Examples
--------
Verify the four published fixtures exactly::

    python scripts/cmf_search.py --verify-known

Search for a degree-1 conservative matrix field (numerical stage + rational
reconstruction + exact completion, with the structured exact fallback)::

    python scripts/cmf_search.py --degree 1 --restarts 50 --seed 0

The exit code is 0 when a field was found and verified exactly (or when
``--verify-known`` passes), 1 when the search found nothing, 2 on invalid
arguments / timeout with no result.
"""

from __future__ import annotations

import argparse
import os
import sys
import time

# Allow running this file directly (``python scripts/cmf_search.py``): put the
# repository root (the parent directory of ``scripts/``) on sys.path so that the
# absolute ``ramanujan.cmf`` imports resolve.
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

import sympy

from ramanujan.cmf.known_fields import verify_known_fields
from ramanujan.cmf.search import find_conservative_field


def _print_matrix(title: str, matrix: sympy.Matrix, indent: int = 2) -> None:
    prefix = " " * indent
    text = sympy.pretty(matrix, use_unicode=True)
    print(f"{prefix}{title}:")
    for line in text.splitlines():
        print(f"{prefix}  {line}")


def _format_diagnostics_summary(diagnostics: dict) -> list[str]:
    lines: list[str] = []
    numeric = diagnostics.get("numeric_stage") or {}
    if numeric:
        lines.append(
            f"numeric stage: {numeric.get('num_starts', 0)} starts, "
            f"{numeric.get('num_converged', 0)} converged, best residual "
            f"{_format_number(numeric.get('best_residual_norm'))}"
        )
    attempts = diagnostics.get("rationalization_attempts") or []
    for attempt in attempts:
        lines.append(
            f"  rational route {attempt.get('order')} "
            f"(max_denominator={attempt.get('max_denominator')}): "
            f"{attempt.get('status')}"
        )
    fallback = diagnostics.get("structured_fallback") or {}
    if fallback:
        lines.append(
            f"structured fallback: {fallback.get('status')} "
            f"({fallback.get('candidates_tested', 0)} candidates tested, "
            f"{fallback.get('rank_deficient_candidates', 0)} rank-deficient, "
            f"{fallback.get('runtime_seconds', 0.0):.2f}s)"
        )
    timings = diagnostics.get("timings") or {}
    if timings:
        parts = [f"{key} {value:.2f}s" for key, value in timings.items()]
        lines.append("timings: " + ", ".join(parts))
    return lines


def _format_number(value) -> str:
    if value is None:
        return "n/a"
    try:
        return f"{float(value):.3e}"
    except (TypeError, ValueError):  # pragma: no cover - defensive
        return str(value)


def _run_verify_known() -> int:
    print("Verifying the four published conservative matrix fields exactly ...")
    results = verify_known_fields()
    failures = 0
    for result in results:
        status = "VERIFIED" if result["verified"] else "FAILED"
        if not result["verified"]:
            failures += 1
        print(
            f"  [{status}] {result['name']:<8s} degree={result['degree']} "
            f"constant={result['constant']:<12s} "
            f"numeric residual={result['residual_norm']:.2e} "
            f"({result['runtime_seconds'] * 1000:.1f} ms)"
        )
    if failures:
        print(f"\n{failures} published field(s) FAILED exact verification.")
        return 1
    print(f"\nAll {len(results)} published fields verified exactly.")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Search for conservative matrix fields: numerical optimisation -> "
            "rational reconstruction -> exact nullspace completion -> exact "
            "symbolic verification."
        )
    )
    parser.add_argument(
        "--degree", type=int, default=1, help="total polynomial degree bound (default: 1)"
    )
    parser.add_argument(
        "--restarts",
        type=int,
        default=50,
        help="number of random numerical restarts (default: 50)",
    )
    parser.add_argument("--seed", type=int, default=0, help="random seed (default: 0)")
    parser.add_argument(
        "--max-denominator",
        type=int,
        default=10**6,
        help="PSLQ coefficient bound for rational reconstruction (default: 10^6)",
    )
    parser.add_argument(
        "--tol",
        type=float,
        default=1e-8,
        help="relative tolerance for rational reconstruction (default: 1e-8)",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=120.0,
        help="wall-clock timeout in seconds (default: 120)",
    )
    parser.add_argument(
        "--max-iter",
        type=int,
        default=200,
        help="maximum Levenberg--Marquardt iterations per restart (default: 200)",
    )
    parser.add_argument(
        "--ansatz-max-coeff",
        type=int,
        default=1,
        help="maximum coefficient of the structured exact fallback ansatz (default: 1)",
    )
    parser.add_argument(
        "--ansatz-max-candidates",
        type=int,
        default=300_000,
        help=(
            "candidate cap for the structured exact fallback enumeration "
            "(default: 300000; raise it, e.g. to 600000, to enable the "
            "degree-2 enumeration)"
        ),
    )
    parser.add_argument(
        "--no-structured-fallback",
        action="store_true",
        help="disable the structured exact fallback (pure three-stage pipeline)",
    )
    parser.add_argument(
        "--curriculum",
        action="store_true",
        help="enable the degree curriculum in the numerical stage",
    )
    parser.add_argument(
        "--deflation",
        action="store_true",
        help="enable numerical deflation to find distinct solutions",
    )
    parser.add_argument(
        "--verify-known",
        action="store_true",
        help="verify the four published fixtures exactly and exit",
    )
    parser.add_argument(
        "--quiet", action="store_true", help="only print the final result"
    )
    args = parser.parse_args(argv)

    if args.verify_known:
        return _run_verify_known()
    if args.degree < 0:
        parser.error("--degree must be >= 0")
    if args.restarts < 0:
        parser.error("--restarts must be >= 0")
    if args.timeout <= 0:
        parser.error("--timeout must be positive")

    deadline = time.monotonic() + args.timeout
    if not args.quiet:
        print("Conservative matrix field search")
        print(
            f"  degree={args.degree} restarts={args.restarts} seed={args.seed} "
            f"max_denominator={args.max_denominator} tol={args.tol:g} "
            f"timeout={args.timeout:g}s"
        )
        print(
            "  pipeline: numerical optimisation -> rational reconstruction -> "
            "exact nullspace completion -> exact symbolic verification"
        )
        print()
    start = time.perf_counter()
    result, diagnostics = find_conservative_field(
        args.degree,
        restarts=args.restarts,
        seed=args.seed,
        max_denominator=args.max_denominator,
        tol=args.tol,
        curriculum=args.curriculum,
        deflation=args.deflation,
        structured_fallback=not args.no_structured_fallback,
        ansatz_max_coeff=args.ansatz_max_coeff,
        ansatz_max_candidates=args.ansatz_max_candidates,
        max_iter=args.max_iter,
        deadline=deadline,
        return_diagnostics=True,
    )
    elapsed = time.perf_counter() - start

    for line in _format_diagnostics_summary(diagnostics):
        if not args.quiet:
            print(line)
    if not args.quiet:
        print()

    if result is None:
        print(f"NO verified conservative matrix field found (degree {args.degree})")
        print(f"total runtime: {elapsed:.2f}s")
        return 1

    print("FOUND a conservative matrix field.")
    print(f"  method: {result.method}")
    print(f"  degree: {result.degree}")
    print(f"  numeric residual of the recovered exact field: {result.residual_norm:.3e}")
    print("  exact symbolic verification: PASSED")
    checks = diagnostics.get("structured_fallback", {}).get("nondegeneracy")
    if not checks:
        for attempt in reversed(diagnostics.get("rationalization_attempts", [])):
            if attempt.get("nondegeneracy"):
                checks = attempt["nondegeneracy"]
                break
    if checks:
        print(
            f"  non-degeneracy: degenerate={checks.get('degenerate')} "
            f"pure_gauge={checks.get('pure_gauge')}"
        )
    print()
    _print_matrix("MX", result.mx)
    _print_matrix("MY", result.my)
    print()
    # Optional exact gauge comparison with the published fixtures (bounded search
    # over small integer gauge matrices; a positive answer is an exact certificate).
    try:
        from ramanujan.cmf.exact import gauge_equivalence_search
        from ramanujan.cmf.known_fields import KNOWN_FIELDS

        comparisons = []
        for field in KNOWN_FIELDS:
            certificate = gauge_equivalence_search(
                result.mx, result.my, field["mx"], field["my"], max_coeff=1
            )
            if certificate.get("found"):
                comparisons.append(
                    f"gauge-equivalent to the published {field['name']} field "
                    f"(G={certificate['G']}, MX scale={certificate['scale_x']}, "
                    f"MY scale={certificate['scale_y']}) -- exact certificate"
                )
        if comparisons:
            print("Comparison with published fields:")
            for line in comparisons:
                print(f"  {line}")
        else:
            print(
                "Comparison with published fields: not gauge-equivalent within the "
                "bounded certificate search (G entries in [-1, 1])."
            )
        print()
    except Exception as exc:  # pragma: no cover - comparison is optional
        print(f"(gauge comparison skipped: {exc})")
    print(f"total runtime: {elapsed:.2f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
