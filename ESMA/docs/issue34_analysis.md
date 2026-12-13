# Issue #34 — exact-integer ESMA sieve: mathematical/technical analysis

This document covers the analysis requested by issue #34: the exact-abort proof, the
benchmark interpretation, an honest treatment of the Möbius-symmetry proposal (item 3), the
Schroeppel–Shamir (SS-DC) proposal (item 5, analysis only), behaviour differences versus the
legacy code, and limitations. Measured numbers are in `ESMA/BENCHMARKS.md`; the commands are
there too.

## 0. What was implemented, and what was rejected

| Issue item | Status |
|---|---|
| 1. Stern–Brocot canonical LHS generation, no per-candidate `sympy.simplify` | implemented (`ESMA/canonical_lhs.py`), 271x faster LHS enumeration on the benchmark set |
| 2. fast exact Berlekamp–Massey over `F_p` with sound early abort | implemented (`ESMA/modular_bm.py`), used incrementally during RCF extraction |
| 3. quotient the LHS space by Möbius symmetry | **rejected as a search-space reduction**; proof + numerical demonstration below. Sound orbit *reporting* tooling implemented (`ESMA/mobius_orbit.py`) |
| 4. multi-prime + CRT validation | implemented; as a sound one-sided filter (default off, `crt_confirm=True` enables) |
| 5. SS-DC subset-sum meet-in-the-middle | **not applicable**; analysis below, no toy implementation written |

## 1. Item 1 — canonical LHS generation

### 1.1 What the legacy enumeration actually does

`SignedRcfEnumeration.create_rational_variations_enum` enumerates all raw integer
coefficient pairs `(P,Q)` in `[-coeff_lim, coeff_lim]^(2·(poly_deg+1))`, computes
`sympy.simplify(P(c)/Q(c))`, skips constant ratios and stores `abs(...)` in a set. Measured
cost on this machine: ~18–35 ms per candidate (the (1,2) run takes 11.1 s for 625 pairs).
Two independent problems:

1. **Not a canonical form.** `sympy.simplify` is heuristic and input-shape dependent: the
   same rational function can be returned in different structures (e.g. `1/(2+2x)` and
   `1/(2*(1+x))` both occur in the legacy output of `(1,2)`; similarly
   `(1+E)/(2+2E)` and `(1+E)/(2*(1+E))`). The legacy set therefore contains duplicate LHS
   *values*: 2 duplicates for `(1,2)`, 8 for `(1,3)`, 3 for `(2,1)` — which are then
   searched twice each. For `(2,1)` sympy additionally rewrites some expressions into
   hyperbolic forms (`E/tanh(1/2)` instead of `(E^2+E)/(E-1)`).
2. **The `min_deg` filter is dead code.** `len(numer) >= min_deg + 1` is always true because
   all raw tuples have length `poly_deg+1`. The documented intent (exclude low-degree
   numerator/denominator) was never enforced.

### 1.2 Canonical form and enumeration

`canonicalize_pair(numerator, denominator)` maps one raw pair to a canonical pair with
exact integer/rational arithmetic only:

1. drop trailing zero coefficients (track actual degrees);
2. divide out the polynomial gcd over `Q` (monic Euclid; fast integer paths for degree-1
   pairs, the dominant case);
3. clear denominators and divide by the positive content of all coefficients;
4. normalize the sign of numerator and denominator *independently* to positive leading
   coefficient — this identifies `f` with `-f`, exactly the equivalence used by the
   legacy `abs()`; it is **not** a projective normalization (`f` and `-f` are distinct
   functions, but the search treats them as one LHS);
5. exclude zero polynomials, constant ratios (`deg P = deg Q = 0`) and enforce the *actual*
   degrees for `min_degree`.

Because gcd/content division can only lower coefficient heights, the canonical
representative of any raw pair in the box is itself in the box. The enumeration scans the
box in increasing height `h = max|coefficient|` and emits each canonical pair once, i.e. a
BFS over coefficient height (the Stern–Brocot analogue): cheap/simple LHS functions first,
no symbolic simplification in the hot loop, sympy expressions built exactly once per unique
pair. The returned set is `{Abs(P(symbol)/Q(symbol))}` — same return shape as legacy.

Result sets are identical **as sets of rational functions** for the four benchmark
configurations (verified numerically at 60 dps in the unit tests and the benchmark; the
canonical set has exactly one expression per distinct function, so it is a strict
sub-multiset of the legacy set). LHS enumeration time drops from 79.35 s to 0.29 s for the
four configurations together; `(1,3)` takes 0.19 s (issue target: well under 2 s).

`min_degree` is now enforced in canonical mode only; the legacy code path keeps its
historic behaviour (documented as buggy) for backward compatibility.

## 2. Items 2 & 4 — modular Berlekamp–Massey sieve

### 2.1 Implementation and output convention

`BerlekampMassey(prime)` is a streaming BM over `F_p`; `berlekamp_massey_mod(seq, prime)`
is the batch wrapper. The output list is in the *same* convention and representation as
`ESMA.massey.slow_massey` (`c[0] = 1`, lowest degree first, symmetric representatives), and
the unit tests assert equality with `slow_massey` on random/Fibonacci/constant/polynomial
sequences; incremental output equals batch output at every prefix. It is used directly by
`create_series_from_shift_reg` and stored in result tuples unchanged.

### 2.2 Sound early-abort proof

Let `(s_n)` be an integer sequence satisfying a linear recurrence of order `L`:
`s_n + c_1 s_{n-1} + ... + c_L s_{n-L} = 0` for all `n >= L`.
Reduce modulo a prime `p`: the same relation holds over `F_p`; if `c_L ≡ 0 (mod p)` the
relation still holds but has smaller effective order. Hence for the reduced sequence, its
linear complexity satisfies `L_p <= L`. BM linear complexity of a prefix is non-decreasing
in the prefix length and bounded by the complexity of the whole sequence, so for every
prefix: `L_p(prefix) <= L`. Therefore

> `L_p(prefix) > threshold` ⟹ no integer recurrence of order `<= threshold` exists.

Aborting on this condition is exact — never a false negative. The predicate is
`modular_bm.should_abort(length, threshold) = length > threshold`, applied to the maximum
over the prime set. With the default (legacy-compatible) acceptance test
`len(lfsr polynomial) < beauty_standard` (`= depth//4`), a candidate that can pass has
linear complexity `<= beauty_standard - 2`, so the default `threshold = beauty_standard - 1`
is conservative: no candidate that legacy would accept can be aborted (this is why the
verified result sets are bit-for-bit identical while 169/448 candidates are aborted).

The unit tests property-test this on random integer recurrences over random primes,
including primes dividing recurrence coefficients (small primes such as 2, 3, 5, 7): the
filter never drops a sequence whose true order is at most the threshold.

### 2.3 Multi-prime + CRT validation (item 4)

`reconstruct_integer_recurrence(seq, primes, max_length)`:

1. run BM over every prime; require all primes to agree on the same complexity
   `L <= max_length`. A prime whose reduction degenerates (e.g. one dividing a leading
   coefficient) can report a *smaller* complexity than the integer recurrence, so
   disagreement is possible; then the candidate cannot be confirmed and is dropped. This
   is why `crt_confirm` is a one-sided (conservative) add-on, disabled by default: it can
   only remove candidates, never add or corrupt a result;
2. CRT the `L+1` coefficients (symmetric representative, implemented locally,
   `crt_reconstruct`);
3. verify the reconstructed integer recurrence **exactly over `Z`** on all terms
   (`verify_integer_recurrence`), return `(coeffs, L)` only if it holds.

This is a sound, one-sided filter: it can only drop candidates whose modular LFSRs disagree
or whose CRT recurrence fails verification; it can never accept a wrong recurrence. It is
disabled by default (`crt_confirm=False`) so that the new default result set equals the
legacy one exactly; a unit test demonstrates a case where a small prime divides the leading
coefficient, the primes disagree, and reconstruction correctly gives up.

### 2.4 Known legacy quirk (documented, not reproduced)

`slow_massey` computes the discrepancy as `d = s[n]` (without reducing it) when the current
polynomial length is 0, so a *negative* input term that is an exact non-zero multiple of
`p` is treated as a non-zero discrepancy even though it is zero in `F_p`. The new modular
implementation uses correct field arithmetic. This can only matter for pathological inputs;
ESMA's `a_0` comes from `floor/ceil` of a non-negative value, and candidates with a zero
term are discarded, so no difference was observed in the acceptance searches (0
`ZeroDivisionError`/quirk events in the benchmark scenario, identical 13 verified results,
all tests pass).

## 3. Integration behaviour differences vs legacy (and why they are safe)

1. **Fewer LHS candidates.** The canonical enumeration deduplicates the structural
   duplicates of the legacy set (2 for `(1,2)`, 8 for `(1,3)`, 3 for `(2,1)`). The
   benchmarked search therefore has 448 vs 456 candidates. Safe: the duplicate expressions
   are numerically the *same* function, so they generate the same RCF and the same result;
   removing them cannot change the verified result set (confirmed: identical 13 results,
   and `APITesting` passes unchanged).
2. **Different sympy structure for equal LHS values.** Some canonical expressions are
   structurally different from the legacy ones (legacy expands e.g. `(1+E)/E` into
   `1 + exp(-1)`, keeps `1/(2+2E)`, or rewrites into hyperbolics). They are the same real
   function; everything downstream (`lambdify` to mpmath, 100-digit verification) is
   numeric, so the search semantics are unchanged. The generic ("build") enumeration in
   `x` is structurally identical to legacy for the small configurations and deduplicates
   for larger ones.
3. **Early abort changes *when* candidates are dropped, not *which*.** Aborts on zero terms
   and on the BM threshold are both redundant with legacy's final checks (legacy extracted
   the full sequence and then discarded zero-containing / long-LFSR candidates). One subtle
   legacy side effect: a `ZeroDivisionError` used to poison the remaining sign periods for
   the same LHS (the `bad_variation` mechanism). If a candidate is now aborted before the
   term at which legacy would have raised, those later sign periods are evaluated instead.
   This can only *add* candidates that legacy skipped; every survivor still has to pass the
   exact same LFSR-length test and the 100-digit numerical verification, so it cannot
   fabricate a result. In the benchmark scenario there are zero such exceptions and the
   results are identical.
4. **`min_deg`** is enforced by canonical mode (actual degrees); legacy keeps the historic
   broken filter. Default is `None`, so nothing changes unless the user asks for it.
5. **Defaults** changed to `lhs_enumeration='canonical'`, multi-prime
   `(199, 1000000007, 1000000009)`, `early_abort=True`. Passing
   `lhs_enumeration='legacy', primes=(199,), early_abort=False` reproduces the legacy
   pipeline (and does so in the benchmark above). If a caller passes a non-default `prime`
   positionally and no `primes`, the single prime `(prime,)` is used, preserving the old
   behaviour of that argument.
6. **Performance details** (not semantic): the LHS `lambdify` function is cached while the
   inner loop iterates over the sign periods of the same LHS; the legacy "Finished
   enumerations" print (a no-op expression statement) now actually prints in legacy mode.
   Search iteration order may differ (sets), only the verified set is contractual.

## 4. Item 3 — Möbius symmetry: why it is NOT a valid search-space reduction

The proposal is to identify LHS functions `f` and `f∘T`, where
`T(x) = (ax+b)/(cx+d)` is an integer Möbius transformation. For ESMA this is invalid.

### 4.1 The argument

ESMA conjectures are statements about the value of one **fixed constant** `c`:
`f(c) = a_0 + b_0/(a_1 + b_1/(...))`. Under the transform, the LHS becomes `f(T(c))`. For
any non-identity integer Möbius `T`, `T(c) ≠ c`: otherwise `c` would satisfy
`c·e^2 + (d-a)·c - b = 0`, i.e. `c` would be algebraic of degree ≤ 2, contradicting the
transcendence/irrationality of the constants ESMA searches (`e`, `π`, Catalan, ...). So
`f∘T` is a conjecture about the *different number* `T(c)`; a true identity for `f(T(c))`
cannot be deduced from one for `f(c)`, and dropping `f∘T` silently drops those conjectures.
The only exact statement is between constants: an identity for `f` at `c` corresponds to an
identity for the same `f` at `T(c)` **after re-running the search for `T(c)`**.

### 4.2 Concrete numerical demonstration (in `tests/test_esma_canonical_lhs.py`)

* `f(x) = x/(x-1)` is a known verified `e` LHS: `f(e) = e/(e-1) = 2.16395...` (conjecture
  `e/(e-1) = 1 + 1/(2 + 3/(2 + 5/(2 + 7/...)))` — this is in the 13 APITesting results).
* `T(x) = x+1`: `f(T(e)) = (e+1)/e = 1 + 1/e = 1.36788...`, macroscopically different from
  `f(e)`; the signed-RCF term sequences for the same sign period `[1,-1]` differ as well.
  So the transformed candidate is a different conjecture and is not redundant.
* All non-identity integer Möbius transforms with entries in `[-2,2]` move `e` by more than
  `1e-40` numerically (tested).
* For `poly_deg = 1`, *every* LHS is a Möbius function, and any two Möbius functions are
  related by `T = f_1^{-1}∘f_2`, whose coefficients are rational and can be scaled to
  integers. A Möbius quotient would therefore collapse the entire degree-1 LHS space (504
  functions for `(1,3)`) into a single orbit — i.e. it would delete all but one conjecture
  about `e`. This is the clearest possible demonstration that the quotient is wrong for
  fixed-constant identities.

### 4.3 Sound tooling that *was* implemented (`ESMA/mobius_orbit.py`)

The tooling is useful for reporting and for searching other constants `T(c)`, not for
pruning:

* `mobius_orbit(expression, symbol='x', limit=2, det_nonzero_only=True)` — all distinct
  exact transforms `f((ax+b)/(cx+d))` for integer matrices in the window; rational
  functions are compared by exact primitive integer polynomial pairs (no floating point);
* `canonical_mobius_rep(...)` — deterministic minimal representative of the finite window
  orbit;
* `same_mobius_orbit(...)` — finite-window equivalence predicate (symmetric);
* `apply_mobius(...)` — exact Möbius action (with group-action unit tests: composition and
  inverse);
* `classify_results_in_orbits(results)` — **post-search report only**, groups
  `find_hits()` results by LHS orbit with a union-find; it never filters or modifies
  results. For `poly_deg=1` it correctly reports one group.

Limitation (honest): the bounded window `[-limit, limit]^4` is not closed under composition
(and the full group is infinite), so `canonical_mobius_rep` is deterministic for a fixed
`(expression, limit)` but is not a quotient invariant; the classification relation is
window-bounded. This is documented in the module and is a consequence of the same fact that
makes the quotient invalid.

## 5. Item 5 — why Schroeppel–Shamir (SS-DC) does not fit the ESMA pipeline

Issue #34 proposed applying Schroeppel–Shamir subset-sum meet-in-the-middle (SS-DC, an
`O(√S)` time/memory algorithm for subset sum) to ESMA. This cannot be dropped in:

* **No subset-sum formulation exists.** An SS-DC instance is: given a multiset of integers
  `A` and target `T`, find a subset with `sum = T`. ESMA's search is: for a LHS rational
  function and a sign period, (i) extract the signed-RCF term sequence by iterating 500-dps
  Möbius transforms (a *sequential* process, not a set of sums), (ii) test it for a short
  linear recurrence (Berlekamp–Massey, polynomial time in `depth`, already microseconds),
  (iii) numerically verify survivors to 100 digits. There is no candidate set of integers
  whose subset sums are searched, and no meet-in-the-middle target to invert. Deriving a
  subset-sum instance would require a different problem formalization (e.g. a lattice
  problem for linear recurrence coefficients), not a drop-in optimization of this pipeline.
* **The bottleneck is elsewhere.** Measured microbenchmarks on this machine (500 dps,
  `depth=105`): extracting the 105 terms costs ~5.1–5.6 ms per candidate, a full 3-prime
  streaming BM costs 0.4 ms (structured) / 3.6 ms (unstructured, and the early abort cuts
  the majority of candidates after ~50 terms), one `lambdify` costs 0.66 ms, and the legacy
  per-candidate `sympy.simplify` cost was ~18–35 ms. The full benchmarked search
  (448 candidates, 13 verified results) is 1.81 s of which extraction dominates; memory
  usage is tiny (no large tables). An `O(√S)` MITM table would not address the actual
  cost, which is high-precision Mobius arithmetic.
* **No soundness gain.** SS-DC would be a search strategy, whereas the current pipeline's
  early abort + CRT verification already gives exact one-sided guarantees; replacing it
  with a heuristic meet-in-the-middle risks losing completeness for no measured benefit.

Conclusion: not implemented (as the task requires, analysis only). The rational directions
for speed are incremental-precision extraction (the existing TODO: avoid computing all 500
digits when only the integer part is needed), better vectorized Möbius composition, and
multiprocessing across the domain — not SS-DC. The LHS enumeration and early abort already
removed the two dominant overheads measured in the baseline.

## 6. Benchmarks (summary — full tables and commands in `BENCHMARKS.md`)

* LHS enumeration, four configurations: **79.35 s legacy → 0.29 s canonical (≈271x)**,
  identical function sets.
* Full `e` search (`cycle_range (2,2)`, `poly_deg 1`, `coeff_lim 2`, `depth 105`):
  **12.74 s legacy settings → 2.36 s new defaults (5.4x)**, both 13 verified results,
  identical result signature.
* Early abort: 62.7 % of candidates aborted; extracted terms 47880 → 26135 (**45.4 %
  fewer**), mean 105.0 → 58.3 terms per candidate (of 105).
* `APITesting`: 3/3 tests pass unchanged (same 13 results).

## 7. Limitations and open questions

1. Canonical LHS enumeration still scans the raw coefficient box
   (`(2L+1)^(2(d+1))` pairs); larger `(d, L)` would benefit from directly generating
   canonical pairs instead of canonicalizing the box. For the benchmarked sizes it is
   already 100–270x faster than legacy.
2. Canonical and legacy sets are equal *as functions*, not symbolically: `sympy.simplify`
   is not canonical, so the legacy set contains structurally different expressions for the
   same values (and duplicates). Structural equality is therefore impossible by
   construction; the tests compare numerically at 60 dps and check the duplicate counts.
3. The early-abort threshold is conservative (`beauty_standard - 1`); a tighter
   `beauty_standard - 2` would be sound too (the acceptance condition is
   `< beauty_standard` on the polynomial length) and would abort slightly earlier. Kept as
   specified to make the acceptance-test equivalence argument trivial.
4. Multi-prime agreement probability is a heuristic strengthening; the exact guarantee is
   only given by the optional `crt_confirm` exact CRT + Z verification (default off to
   preserve legacy-identical results; it never added a result and never dropped a correct
   one in the benchmark).
5. The legacy `slow_massey` negative-multiple-of-`p` quirk is not reproduced (correct field
   arithmetic instead); no observable difference in the acceptance searches.
6. `min_deg` is fixed only in canonical mode; legacy keeps its historic bug by design
   (backward compatibility).
7. Möbius tooling is window-bounded (see 4.3); the quotient itself is rejected for the
   mathematical reason in 4.1–4.2, not because of tooling limitations.
8. All timings are from one machine and one Python/sympy version; relative behaviour (and
   the asymptotic arguments) are expected to transfer, absolute numbers are not.
