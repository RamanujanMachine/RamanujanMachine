# ESMA exact-integer sieve — benchmarks (issue #34)

All numbers below are **really measured** on the development machine with the commands
shown, no network access, no synthetic numbers. Measurements were taken on 2026-12-13.

Environment:

```
python 3.13.14
sympy 1.14.0
mpmath 1.3.0
Windows-11-10.0.26300-SP0
AMD64 Family 26 Model 68 Stepping 0, AuthenticAMD
```

## Commands

```powershell
# from the worktree root (C:\rm-work\esma)
python -m unittest tests.test_esma_canonical_lhs tests.test_esma_modular_bm tests.test_esma_incremental_extraction -v
python -m unittest tests.test_constants tests.test_large_catalan -v

# the full APITesting suite (real searches, requires ESMA on PYTHONPATH and cwd=ESMA)
cd ESMA
$env:PYTHONPATH='C:\rm-work\esma'
python -m unittest APITesting -v

# this benchmark (about 95 s in total)
cd ESMA
python benchmark_issue34.py
```

`python benchmark_issue34.py --help` lists the optional flags (`--skip-lhs`,
`--skip-search`, `--quick`, `--json-out`). Sum of `legacy_time` + `canonical_time` in the
LHS benchmark is 79.6 s of the total wall time; the rest is the search benchmark.

## 1. LHS enumeration: legacy `sympy.simplify` vs canonical exact-integer generation

Both paths enumerate with `sym_constant=e`.  The legacy time is measured by
`SignedRcfEnumeration(...).create_rational_variations_enum()` with
`lhs_enumeration='legacy'`; the canonical time is measured by the canonical generator that
the default code path delegates to,
`canonical_lhs.create_canonical_lhs_enumeration(poly_deg, coeff_lim, symbol=e)`.
"expressions" is the size of the returned `set`; "distinct functions" is the number of
distinct numerical values of the LHS (60 dps) — the legacy set contains a few duplicate
representations of the same rational function, the canonical set contains exactly one
expression per function.

| poly_deg | coeff_lim | legacy time | legacy expressions | distinct functions | canonical time | canonical expressions | same functions |
|---|---|---|---|---|---|---|---|
| 1 | 1 | 0.98 s | 12 | 12 | **0.0036 s** | 12 | yes |
| 1 | 2 | 11.13 s | 114 | 112 | **0.030 s** | 112 | yes |
| 1 | 3 | 53.38 s | 512 | 504 | **0.190 s** | 504 | yes |
| 2 | 1 | 13.86 s | 135 | 132 | **0.069 s** | 132 | yes |

Total: **79.35 s legacy → 0.29 s canonical (≈271x speed-up)**; the LHS function sets are
identical (verified numerically at 60 dps, `same_function_set: true` for all four rows).

Notes:

* the issue's target "`poly_deg=1, coeff_lim=3` well under 2 s" is met by a factor ≈10
  (`create_canonical_lhs_enumeration(1, 3, symbol=e)` takes 0.19 s);
* the legacy set contains 2 / 8 / 3 structural duplicates for the (1,2) / (1,3) / (2,1)
  configurations (same rational function, different sympy structure, caused by
  `sympy.simplify` being input-shape dependent). The canonical enumeration deduplicates
  those, so the search domain shrinks by 8 (2 LHS × 4 sign periods) candidates for the
  benchmarked search — without changing any result (see section 2);
* the documented spec table ("unique LHS") listed 12 / 114 / 512 / 132 for those
  configurations; that is the *structural* legacy count. The corresponding true numbers of
  distinct functions are 12 / 112 / 504 / 132 (measured as above), and the canonical
  generator produces exactly one expression per distinct function.

## 2. Full search: `e`, `cycle_range (2,2)`, `poly_deg 1`, `coeff_lim 2`, `depth 105`

Legacy settings: `lhs_mode=legacy`, `primes=(199,)`, `early_abort=False`.
New defaults: canonical LHS, `primes=(199, 1000000007, 1000000009)`, `early_abort=True`.
Timing is the wall time of `find_signed_rcf_conj()` plus `verify_results()`.

| configuration | total | search | verify | domain candidates | candidates reaching verification | verified results |
|---|---|---|---|---|---|---|
| legacy settings | 12.74 s | 12.12 s | 0.62 s | 456 | 196 | 13 |
| new defaults | **2.36 s** | 1.81 s | 0.55 s | 448 | 167 | 13 |

* **verified results are identical** (13 results; compared as
  `(lhs value at 60 dps, sign period, LFSR initialization, LFSR polynomial)` sets).
* total speed-up **5.4x**; the search phase alone is 6.7x faster.
* 8 of the 456 legacy candidates are redundant duplicates of other candidates (same LHS
  function); the canonical domain has 448 distinct candidates.

## 3. Early-abort effectiveness (same search)

`depth = 105`; the threshold is `beauty_standard - 1 = depth//4 - 1 = 25`.

| metric | legacy extraction | new defaults |
|---|---|---|
| candidates | 456 | 448 |
| aborted on a zero term | (candidate discarded after full extraction) | 112 |
| aborted on BM length > threshold | – | 169 |
| aborted on `ZeroDivisionError` | 0 | 0 |
| extracted terms | 47880 (classic: 456 × 105) | **26135** |
| mean terms per candidate | 105.0 | **58.3** |
| terms saved | – | 21745 (**45.4 %**) |

62.7 % of the candidates are aborted early (28 % of them because LFSRs longer than the
sound threshold appear after a few dozen terms). `find_signed_rcf_conj`'s wall time drops
accordingly; the remaining cost is dominated by the 500-dps Möbius extraction of the
surviving candidates (see `docs/issue34_analysis.md`).

## 4. APITesting

`python -m unittest APITesting -v` (cwd `ESMA`, `PYTHONPATH=<worktree>`):

```
Ran 3 tests in 4.5-5.3s
OK
```

The three tests still verify the same 13 results for the `e`, `cycle_range 2 2`,
`poly_deg 1`, `coeff_lim 2`, `depth 105` search, and the same built LHS enumerations
(`112` canonical LHS functions are loaded when the pickled `x`-enumeration is reused).
`APITesting.py` was **not modified**.
