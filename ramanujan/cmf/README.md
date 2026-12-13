# Conservative matrix fields: numerical search and exact certification

This package implements the three-stage algorithm proposed in issue #35 for
finding **conservative matrix fields (CMFs)** and certifying them *exactly*:

1. numerical optimisation of the CMF residual with gauge/sphere normalisation and
   an analytic Jacobian,
2. rational reconstruction of one of the two matrices with PSLQ (continued
   fractions as fallback),
3. exact completion of the missing matrix via a rational nullspace and exact
   symbolic verification.

Only stage 3 -- an exact polynomial identity over `QQ` -- can accept a result.
Numerical residuals are reported for diagnostics but never count as success.

## Definition and parameter count

A CMF of degree `d` is a pair of 2x2 matrices whose entries are polynomials of
total degree `<= d` in `x, y`, satisfying

```
MX(x, y) * MY(x+1, y) == MY(x, y) * MX(x, y+1)      for all x, y.
```

With `nmon(d) = (d+1)(d+2)/2` monomials and 4 entries per matrix, each matrix has
`4*nmon(d)` coefficients and the pair has `N = 8*nmon(d)` parameters. The
residual has `nres = 4*nmon(2d)` polynomial coefficients:

| d | nmon(d) | parameters per matrix | parameters total N | residual coefficients nres |
|---|---------|-----------------------|--------------------|-----------------------------|
| 1 | 3       | 12                    | 24                 | 24                          |
| 2 | 6       | 24                    | 48                 | 60                          |
| 3 | 10      | 40                    | 80                 | 120                         |
| 6 | 28      | 112                   | 224                | 364                         |

## Package layout

```
ramanujan/cmf/
  polymatrix.py    PolyMatrix: 2x2 polynomial matrices (float or exact sympy coeffs)
  residual.py      bilinear residual tensor C, analytic Jacobian, linear operators
  optimize.py      Levenberg--Marquardt (generic + sphere-constrained multistart)
  rationalize.py   PSLQ / continued-fraction rational reconstruction, canonical forms
  exact.py         exact verification, nullspace completion, non-degeneracy checks,
                   bounded exact gauge-equivalence certificate
  known_fields.py  the four published fixtures (e, pi, zeta(2), zeta(3))
  search.py        the three-stage pipeline and the structured exact fallback
  __init__.py      public API
scripts/cmf_search.py   command line interface
tests/test_cmf_field.py, tests/test_cmf_search.py   unittest suites
```

## The bilinear residual tensor (key implementation trick)

The residual is *bilinear* in the two coefficient vectors `theta_x` (for `MX`)
and `theta_y` (for `MY`).  Building the condition on the monomial basis only
gives a cached **integer** tensor `C[j, k, r]` such that

```
r_r(theta) = sum_{j,k} theta_x[j] * theta_y[k] * C[j, k, r]
Jx[j, r]   = sum_k theta_y[k] * C[j, k, r]          (d r / d theta_x)
Jy[k, r]   = sum_j theta_x[j] * C[j, k, r]          (d r / d theta_y)
L[r, k]    = sum_j theta_x[j] * C[j, k, r]          (L @ theta_y = r, fixed MX)
M[r, j]    = sum_k theta_y[k] * C[j, k, r]          (M @ theta_x = r, fixed MY)
```

A single cached object therefore provides the residual, its analytic Jacobian
and both linear operators used by the search and the exact completion.  The
tensor has shape `(n, n, nres)` and small integer entries (`int64`); for `d=6`
it is about 36 MB, for `d<=2` it is negligible.  This is what makes multi-start
optimisation cheap (hundreds of restarts per degree-1 search take well under a
second).

## Stage 1 -- numerical optimization

The condition is homogeneous of degree 2 in the pair `(MX, MY)`: for constants
`a, b != 0` the residual of `(a*MX, b*MY)` is `a*b` times the residual of
`(MX, MY)`.  Unconstrained minimisation of `||R||^2` therefore has the trivial
infimum `0` at `MX = MY = 0`.  We remove the scaling gauge by constraining

```
||theta_x|| = ||theta_y|| = 1          (product of two unit spheres).
```

Every exact solution can be rescaled to satisfy the constraints (the residual
stays zero), so nothing is lost.  **We deliberately do not use** the two
coefficient gauge fixings `A(0,0)=1, E(0,0)=1` from the issue: they fail for the
published `e` field, whose `A(0,0)` and `E(0,0)` coefficients are `0` and `-1`.

`optimize.py` contains

* `levenberg_marquardt(fun, jac, theta0, ...)` -- a small dependency-free LM
  (normal equations solved with `numpy.linalg.lstsq`, multiplicative damping,
  residual/step tolerances), and
* `minimize_residual(degree, theta_x0, theta_y0, ...)` -- **projected
  (Riemannian) LM on the product of spheres**: the Gauss-Newton step is computed
  in the tangent space of `S^{n-1} x S^{n-1}` (orthonormal tangent bases from an
  SVD) and retracted by normalising the two blocks.  Optional deflation adds a
  `sqrt(w)/(||theta-theta_j||+eps)` residual row per already-found solution to
  push later restarts towards *different* solutions.
* `multi_start_search(degree, restarts, seed, ...)` -- deterministic random
  restarts (`numpy.random.default_rng(seed)`), optionally with a degree
  *curriculum* (solve degree `d-1`, embed the best solution into degree `d` as an
  extra start), returning candidates sorted by residual norm.
* `fix_gauges(theta_x, theta_y, degree)` -- the largest-coefficient anchoring used
  to prepare rational reconstruction: each block is scaled so that its
  largest-magnitude coefficient becomes exactly `+1` (sign included).  This is a
  legal `MX -> a*MX`, `MY -> b*MY` gauge and leaves the published `e` fixture
  rational (all its coefficients are small integers; canonicalisation of the
  rational reconstruction is scale invariant).

## Stage 2 -- rational reconstruction

`rationalize.py`:

* `rationalize_vector(values, max_denominator, tol)` scales the vector by
  `max|values|` (removing the global scale gauge), recovers one integer relation
  per scaled coefficient with `mpmath.pslq([x, 1])` (60 decimal digits; a
  continued-fraction fallback is used when PSLQ fails), rationalises the scale
  itself, and requires the *common denominator* to be `<= max_denominator` and
  the absolute reconstruction error to be `<= tol * max|values|`.  It returns
  `list[sympy.Rational]` or `None` plus diagnostics (`reason`,
  `max_denominator_used`, `max_error`, `relative_error`, `methods`, ...).
* `rationalize_matrix(theta, degree, ...)` returns a **canonical primitive
  integer** matrix (denominators cleared, divided by the coefficient gcd, global
  sign fixed by the first non-zero coefficient) or `None`.

`tol` is relative to the largest coefficient magnitude.  A candidate is never
trusted on numerical grounds: exact completion/verification is the arbiter, so
a loose `tol` (e.g. `1e-6` when starting from a noisy solution) is acceptable in
the pipeline, while the unit tests use tight tolerances to check that genuinely
irrational data is rejected (e.g. `[sqrt(2), sqrt(3), sqrt(5), sqrt(7)]` with
`tol=1e-13` and `max_denominator=10^6` is rejected).

## Stage 3 -- exact completion and verification

For fixed `MX` the condition is linear in `MY` (and vice versa).  From the
integer tensor, `exact.py` builds the exact rational operator (after clearing
denominators of the given matrix), computes its nullspace over `QQ` with sympy,
and returns the canonical primitive integer generator.  Nullspace dimensions and
runtimes for the published fixtures (this machine, Python 3.13, sympy 1.14):

| fixture | degree | operator shape | nullspace dim | runtime |
|---------|--------|----------------|---------------|---------|
| e       | 1      | 24 x 12        | 1             | 0.020 s |
| pi      | 2      | 60 x 24        | 1             | 0.036 s |
| zeta(2) | 2      | 60 x 24        | 1             | 0.023 s |
| zeta(3) | 6      | 364 x 112      | 1             | 0.118 s |

If the nullspace dimension exceeds one, any non-zero rational combination is a
valid second matrix; an optional numerical `numeric_my` selects the combination
closest to it (exact rational least squares on the Gram matrix; for a
one-dimensional nullspace the scale is irrelevant and the primitive integer
generator is used -- this is documented because the combination choice does not
affect exactness).  Completion is also available in the other direction
(`complete_first_matrix`) for the "rationalise MY first" fallback.

`verify_conservative(mx, my)` expands
`MX*MY(x+1,y) - MY*MX(x,y+1)` symbolically and checks that every entry is the
zero polynomial.  `nondegeneracy_checks(mx, my)` reports: both matrices non-zero,
not both constant, `det(MX)` and `det(MY)` not identically zero, an explicit
`degenerate` flag with reasons, and a pure-gauge (coboundary) flag.  Pure gauge
fields are detected exactly in a bounded way: a polynomial `S` with constant
non-zero determinant satisfying `S*MX = S(x+1,y)` and `S*MY = S(x,y+1)` is looked
for by solving a rational linear system in the coefficients of `S` (degree
`<= matrix degree`, matrices of degree `<= 3` only).  Example: for
`S = [[1, y], [x, 1+x*y]]` (det `S = 1`) the construction
`MX = S^-1 S(x+1,y) = [[1-y,-y^2],[1,1+y]]`,
`MY = S^-1 S(x,y+1) = [[1,1],[0,1]]` verifies and is flagged as pure gauge.

### Gauge freedom

`MX -> a*MX`, `MY -> b*MY` (`a, b in Q*`) and simultaneous conjugation
`MX, MY -> G MX G^-1, G MY G^-1` (`G in GL_2(Q)`) preserve the condition.  The
numeric stage fixes the two scalings with the sphere constraints; the rational
stage fixes them again with largest-coefficient anchoring and canonical
primitive form.  `exact.gauge_equivalence_search(mx1, my1, mx2, my2)` searches
integer gauge matrices `G` with entries in `[-k, k]`, filters them with a fast
floating point pre-check and proves surviving candidates exactly with
`proportional_ratio`; it is a *bounded certificate*, not a complete decision
procedure.  It is what certifies that the field recovered by the degree-1
experiment is the published `e` field up to gauge.

## Search pipeline

`search.find_conservative_field(degree, restarts, seed, max_denominator, tol, ...)`
runs exactly the issue's pipeline:

1. multi-start sphere-constrained LM -> best candidate;
2. gauge-fix scales; rationalise `MX`, complete `MY` from the exact nullspace,
   verify symbolically, run non-degeneracy checks;
3. on failure: rationalise `MY` first and complete `MX`; then repeat both with
   `max_denominator` increased 100x once;
4. on failure: optionally run the **structured exact fallback**
   `exact_ansatz_search`.

The fallback enumerates a sparse *companion-gauge* integer ansatz

```
MX = [[0, p(x)], [q(x), r(x, y)]]
```

with coefficients in `[-k, k]` (k=1 by default, 7 free coefficients for d=1,
i.e. 3^7 = 2187 candidates).  A batched SVD filter over the exact tensor keeps the
candidates whose completion system is rank deficient; the survivors are completed
**exactly** over `QQ`, verified symbolically and filtered (non-zero, non-constant
and non-zero determinant for both matrices, then the non-degeneracy checks).  The
first fully verified field is returned.  This is a structural enumeration of a
gauge-inspired family, not a blind search of all degree-`d` CMFs -- see the
limitations.  `--ansatz-max-candidates` allows raising the (default) 300000
candidate cap that protects the fallback against accidental huge enumerations.

## Published fixtures

`known_fields.py` contains the four fields published at
<https://ramanujanmachine.com/discovered-conservative-matrix-fields/> (e, pi,
zeta(2) -- rational coefficients, zeta(3) -- degree 6).  `--verify-known`
verifies all four exactly; runtime ~0.09 s.

## How to run

```bash
# verify the four published fields exactly
python scripts/cmf_search.py --verify-known

# search for a degree-1 field (the documented experiment)
python scripts/cmf_search.py --degree 1 --restarts 200 --seed 0

# pure three-stage pipeline, without the structured fallback
python scripts/cmf_search.py --degree 1 --restarts 200 --seed 0 --no-structured-fallback

# tests (stdlib unittest, no pytest)
python -m unittest tests.test_cmf_field tests.test_cmf_search -v
```

Other CLI flags: `--max-denominator`, `--tol`, `--timeout` (wall clock seconds),
`--max-iter`, `--ansatz-max-coeff`, `--ansatz-max-candidates`, `--curriculum`,
`--deflation`, `--quiet`. Exit codes: 0 field found/verified, 1 nothing found,
2 invalid arguments.

## Experiment results (real, measured)

Environment: Python 3.13.14, sympy 1.14, mpmath 1.3, numpy 2.5, Windows; native
runtimes, no network.

### `python scripts/cmf_search.py --degree 1 --restarts 200 --seed 0`

Total runtime **~0.9 s** inside the CLI (numeric stage 0.67 s, structured fallback 0.12 s; the remaining time is gauging/printing/import-free bookkeeping -- process start-up including sympy is about 1.4 s extra).

* Numerical stage: **200 of 200 random starts converged** (residual norm
  `< 1e-8`); best residual `1.98e-15`.  This is expected: the degree-1 solution
  set is positive-dimensional (see below), so generic starts land on it.
* Rational reconstruction of the generic best solution **failed** in all four
  routes (MX-first, MY-first, each with `max_denominator = 10^6` and `10^8`):
  every route reports *"common denominator of the reconstruction exceeds
  max_denominator"* (recovered common denominators have 37-79 decimal digits).
  This is the honest outcome: a generic real point of the positive-dimensional
  degree-1 solution set is irrational.
* The structured exact fallback succeeded in **0.12 s**: 2000 candidates scanned,
  1261 rank-deficient, 10 exact completions, 1 fully verified field.
* Recovered field (exact, verified symbolically, numeric residual `0.0`):

```
MX = [[ 0,      -x - 1    ],        MY = [[ 1,      x + 1      ],
      [ -1,     -x - y - 1]]              [ 1,      x + y + 2  ]]
```

* **Gauge comparison (exact certificate)**: with `G = diag(-1, 1)` (entries in
  `[-1,1]`), `MX_exact = 1 * G * MX_recovered * G^-1` and
  `MY_published = -1 * G * MY_recovered * G^-1` -- i.e. the recovered field is
  **exactly the published `e` field up to gauge** (`MX` scale 1, `MY` scale -1).

Answer: yes, the degree-1 search finds a **verified** CMF, and it is the
published `e` field up to gauge.  It is found by the structured exact fallback,
not by rationalising a generic random-restart solution.

### Why generic numerical solutions cannot be rationalised

At the published exact fields the residual Jacobian (24 parameters for d=1) has
numerical rank 14, resp. nullity 10 -- and only 5 of those null directions are
gauge directions (3 infinitesimal conjugations + 2 independent scalings).  The
same qualitative picture holds for the other fixtures (pi: nullity 14 of 48;
zeta(2): 10 of 48; zeta(3): 24 of 224).  Hence the solution set is a
positive-dimensional variety, random starts converge to *generic real* points,
and rational reconstruction of such a point is impossible in principle.  A
numerical solution must either start near a rational point or be recovered by a
structured exact method -- both are demonstrated here.

### Seeded end-to-end recovery (standard three-stage pipeline, no fallback)

Start from the published `e` field + deterministic Gaussian noise (seed 12345,
sigma `1e-8`), optimise, gauge-fix, rationalise `MX` (`tol=1e-6`), complete `MY`
from the rational nullspace and verify exactly.  Runtime **0.025 s**; `MX`
recovered exactly (`==` published `MX`), `MY == -published MY`; exact
verification passed.  This is the seeded acceptance test in
`tests/test_cmf_search.py::TestSeededEndToEnd`.

### Honest negative control

`python scripts/cmf_search.py --degree 1 --restarts 200 --seed 0 --no-structured-fallback`
prints *"NO verified conservative matrix field found"* and exits 1: the plain
three-stage pipeline does not suffice from random starts.

### Degree 2

`python scripts/cmf_search.py --degree 2 --restarts 10 --seed 0` (defaults):
numeric stage converges 10/10 (best residual `3.0e-14`), rational reconstruction
fails for the same reason as above, and the fallback is skipped because the
sparse ansatz would need 3^12 = 531441 > 300000 candidates -> no field.
With `--ansatz-max-candidates 600000` the fallback instead finds a genuine
verified degree-2 field in **1.2 s** (4000 candidates scanned, 112 exact
completions):

```
MX = [[0, -x - 1], [-x - 1, x^2 - x*y - y - 1]],   MY = [[-x + y + 2, -1], [-1, 0]]
```

`det(MX) = -(x+1)^2`, `det(MY) = -1`; it is *not* gauge-equivalent to the
published `e`/`pi`/`zeta(2)` within the bounded certificate search and is not
detected as a pure-gauge field up to `S` degree 4.  We have **not** established
whether it is a genuinely new field or a member of a trivial family -- that is
an open question, and we do not claim novelty.

### Optional numerical refinements

* `--curriculum`: degree-1 curriculum (solve degree 0, embed, optimise) runs in
  ~0.02 s and converges; it does not change the outcome for d=1.
* `--deflation`: with 6 restarts the residuals were
  `3.5e-11, 1.4e-10, 3.6e-9, 4.3e-9, 3.6e-5, 7.2e-5` -- by design, deflated
  restarts are repelled from already-found solutions and some stop at local
  minima.  Deflation is useful for enumerating *distinct* solutions, not for the
  degree-1 recovery reported above.

## Tests

```bash
python -m unittest tests.test_cmf_field tests.test_cmf_search -v
```

Result: **42 tests, all pass, ~2 s** on the machine above.  Coverage includes:
monomial ordering and `PolyMatrix` arithmetic against sympy; tensor residual
against the independent `PolyMatrix` residual and the analytic Jacobian against
central finite differences (~`1e-6`); generic LM convergence; sphere-constrained
minimisation; `fix_gauges`; PSLQ round trips on all four published fields
(perturbed by `< 1e-12`), `1/2` recovery and rejection of irrational data; exact
verification of all four fixtures; exact completion for `e` (and `zeta(3)`,
including its nullspace dimension and runtime); a deliberately wrong matrix
failing; the pure-gauge fixture; the exact gauge-equivalence certificate to `e`;
the seeded end-to-end recovery; the structured fallback; the honest negative
result without the fallback; determinism of the seeded search; timeouts; and the
CLI (`--verify-known`, degree-1 search, failure exit code).

## Limitations

* **Novelty / gauge classification is bounded.**  Gauge equivalence is decided
  only by a bounded search over small integer `G` (entries in `[-1,1]` by
  default) and by direct comparison for the trivial cases; a general exact
  gauge-equivalence decision (conjugacy of 2x2 polynomial matrices over `QQ`) is
  not implemented.
* **Pure-gauge detection is bounded**: polynomial `S` of degree `<=` matrix
  degree, only for fields of degree `<= 3`.  A pure-gauge field whose certificate
  matrix has higher degree would not be flagged.
* **Generic solutions are not rationalisable.**  Because the solution sets are
  positive-dimensional (even after quotienting the gauge action), random-restart
  numerical solutions are generic real points and cannot be reconstructed
  rationally.  The pipeline must start near a rational point (seeded scenario) or
  use a structured exact method.
* **The structured fallback is a sparse degree-1 oriented exhaust.**  It uses the
  companion-gauge ansatz shape and small integer coefficients.  For d=2 the
  default 3^12-candidate enumeration is disabled; the published degree-2 fields
  (coefficient magnitude 2 in `(x+1)^2` / `(2x+1)`) would require
  `5^12 ~ 2.4e8` candidates, which is infeasible with the current implementation.
* **Numerical search**: the projected LM is a local method; in higher degrees the
  solution sets may have components that random starts do not reach.  Deflation
  is a simple repulsion penalty, not a complete enumeration of distinct
  solutions.
* **Degree scaling**: the integer tensor grows as `n^2 * nres` (`d=6`: ~36 MB,
  `n=112`, `nres=364`); exact completion of the zeta(3) fixture takes ~0.12 s.
  Degrees much beyond 6 are not practical with this dense representation.
* **No network, no new dependencies**: only numpy, sympy, mpmath (and the
  standard library) are used.

## Open questions

* Is there a rational parametrisation (or a rational canonical cross-section) of
  the degree-1 solution variety?  If so, a generic numerical solution could be
  mapped to a rational field *without* starting near one, making the three-stage
  pipeline work from arbitrary restarts.
* Which of the many rational degree-1 fields (the ansatz family contains
  hundreds) are genuinely new / mathematically non-trivial, as opposed to
  gauge-equivalent copies or pure-gauge families?
* Is the degree-2 field found above a new CMF?  Decide its novelty and its
  continued-fraction value.
* A fast, complete exact novelty/shift-equivalence classifier for rational CMFs.
* Smarter structured ansätze (rational coefficients, degree-aware sparsity,
  metacyclic/continued-fraction-derived templates) to reach the published
  degree-2 and degree-6 fields by exact elimination instead of exhaustive
  enumeration.

## References

The mathematical background (conservative matrix fields, gauge freedom, and the
published `e`, `pi`, `zeta(2)`, `zeta(3)` fields) is described on
<https://ramanujanmachine.com/discovered-conservative-matrix-fields/> and in
issue #35 of the Ramanujan Machine repository.
