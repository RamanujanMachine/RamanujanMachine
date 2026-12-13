"""
ESMA/benchmark_issue34.py
=========================

Reproducible benchmark for issue #34 (exact-integer ESMA sieve).

Measures, with no network access and only local computation:

1. legacy vs canonical LHS enumeration: wall time, expression counts and equality of the
   enumerated *rational functions* (numerically at 60 dps) for
   ``(poly_deg, coeff_lim) in {(1,1), (1,2), (1,3), (2,1)}``;
2. the full ESMA search for ``e``, ``cycle_range (2,2)``, ``poly_deg 1``, ``coeff_lim 2``,
   ``depth 105`` with legacy settings (``lhs_mode=legacy, primes=(199,), early_abort=False``)
   versus the new defaults (canonical LHS, multi-prime, early abort): wall time, candidate
   count, number of candidates reaching verification and number of verified results - the
   verified results must be identical;
3. early-abort effectiveness: candidates aborted, terms extracted, mean terms per candidate.

Usage::

    cd ESMA
    python benchmark_issue34.py            # everything (~2-3 minutes)
    python benchmark_issue34.py -h
    python benchmark_issue34.py --skip-lhs --json-out bench.json

The results in ``ESMA/BENCHMARKS.md`` were produced with the plain command above.
"""

import argparse
import json
import os
import platform
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
for _path in (SCRIPT_DIR, REPO_ROOT):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import mpmath  # noqa: E402
import sympy  # noqa: E402

from canonical_lhs import create_canonical_lhs_enumeration  # noqa: E402
from enumerate_over_signed_rcf import SignedRcfEnumeration  # noqa: E402

# Use sympy's own e, so the benchmark does not depend on ramanujan.constants (which needs
# the separate SymPy >= 1.13 import fix in tests/test_constants.py).
E = sympy.E

DEFAULT_LHS_CONFIGS = ((1, 1), (1, 2), (1, 3), (2, 1))

SEARCH_SETTINGS = dict(cycle_len_range=(2, 2), depth=105, coefficients_limit=2,
                       poly_deg=1, min_deg=None, do_print=False)
LEGACY_SEARCH = dict(lhs_enumeration='legacy', primes=(199,), early_abort=False)
NEW_SEARCH = dict(lhs_enumeration='canonical', primes=None, early_abort=True)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def evaluate_expression_set(expressions, constant, dps=60):
    """Set of ``nstr`` keys of the expressions evaluated at ``constant`` (60 dps)."""
    keys = set()
    with mpmath.workdps(dps):
        for expression in expressions:
            function = sympy.lambdify((), expression, modules='mpmath')
            keys.add(mpmath.nstr(function(), 40))
    return keys


def format_seconds(seconds):
    return '%.2f s' % seconds


def verified_signature(verified_results):
    """Canonical, comparable description of verified results."""
    signature = set()
    with mpmath.workdps(60):
        for result in verified_results:
            lhs = sympy.lambdify((), result[0], modules='mpmath')()
            signature.add((mpmath.nstr(lhs, 30), tuple(result[1]),
                           tuple(result[2]), tuple(result[3])))
    return signature


# ---------------------------------------------------------------------------
# 1. LHS enumeration
# ---------------------------------------------------------------------------

def benchmark_lhs_enumeration(configs, do_print=True):
    records = []
    constant = E
    for poly_deg, coeff_lim in configs:
        if do_print:
            print('  LHS enumeration (poly_deg=%d, coeff_lim=%d) ...' % (poly_deg, coeff_lim),
                  end='', flush=True)
        start = time.perf_counter()
        legacy_enum = SignedRcfEnumeration(sym_constant=constant, cycle_len_range=None,
                                           coefficients_limit=coeff_lim, poly_deg=poly_deg,
                                           do_print=False, lhs_enumeration='legacy')
        legacy_set = legacy_enum.create_rational_variations_enum()
        legacy_time = time.perf_counter() - start

        start = time.perf_counter()
        canonical_set = create_canonical_lhs_enumeration(poly_deg, coeff_lim, symbol=constant)
        canonical_time = time.perf_counter() - start

        legacy_values = evaluate_expression_set(legacy_set, constant)
        canonical_values = evaluate_expression_set(canonical_set, constant)
        same_functions = legacy_values == canonical_values
        record = {
            'poly_deg': poly_deg,
            'coeff_lim': coeff_lim,
            'legacy_time': legacy_time,
            'canonical_time': canonical_time,
            'legacy_expressions': len(legacy_set),
            'legacy_distinct_functions': len(legacy_values),
            'canonical_expressions': len(canonical_set),
            'same_function_set': same_functions,
        }
        records.append(record)
        if do_print:
            print(' legacy %s (%d exprs / %d functions), canonical %s (%d exprs), equal=%s'
                  % (format_seconds(legacy_time), len(legacy_set), len(legacy_values),
                     format_seconds(canonical_time), len(canonical_set), same_functions))
    return records


# ---------------------------------------------------------------------------
# 2/3. full search
# ---------------------------------------------------------------------------

def run_search(settings, label, do_print=True):
    enum = SignedRcfEnumeration(sym_constant=E, **SEARCH_SETTINGS, **settings)
    start = time.perf_counter()
    intermediate = enum.find_signed_rcf_conj()
    search_time = time.perf_counter() - start
    start = time.perf_counter()
    verified, recurring = enum.verify_results(intermediate)
    verify_time = time.perf_counter() - start
    stats = dict(enum.search_stats)
    stats['search_time'] = search_time
    stats['verify_time'] = verify_time
    stats['total_time'] = search_time + verify_time
    stats['reached_verification'] = len(intermediate)
    stats['verified'] = len(verified)
    stats['recurring_values'] = len(recurring)
    stats['verified_signature'] = verified_signature(verified)
    if do_print:
        print('  %-22s total %8s  search %7s  verify %6s | candidates %3d, to verification %3d, verified %2d'
              % (label, format_seconds(stats['total_time']), format_seconds(search_time),
                 format_seconds(verify_time), stats['candidates'], len(intermediate), len(verified)))
    return stats


def benchmark_search(do_print=True):
    if do_print:
        print('  legacy settings: lhs_mode=legacy, primes=(199,), early_abort=False')
    legacy = run_search(LEGACY_SEARCH, 'legacy settings', do_print=do_print)
    if do_print:
        print('  new defaults   : canonical LHS, multi-prime, early abort')
    canonical = run_search(NEW_SEARCH, 'new defaults', do_print=do_print)
    identical = legacy['verified_signature'] == canonical['verified_signature']
    if do_print:
        print('  verified results identical: %s' % identical)
        if not identical:
            print('  !!! VERIFIED RESULT SETS DIFFER !!!')
            print('  only legacy:', legacy['verified_signature'] - canonical['verified_signature'])
            print('  only new   :', canonical['verified_signature'] - legacy['verified_signature'])
        print('  speedup (total): %.1fx' % (legacy['total_time'] / canonical['total_time']))
    result = {'legacy': legacy, 'canonical': canonical, 'verified_identical': identical}
    return result


def summarise_early_abort(legacy_stats, canonical_stats, depth, do_print=True):
    def mean_terms(stats):
        return stats['terms_extracted'] / max(stats['candidates'], 1)

    # The historic implementation always extracted the full ``depth`` terms (it only
    # checked the zero term afterwards), so the honest baseline for "terms extracted" is
    # ``candidates * depth``.  The legacy-settings run of the new streaming implementation
    # already stops at a zero term (which discards the candidate anyway and cannot change
    # results), so it is reported separately for context.
    classic_terms = legacy_stats['candidates'] * depth
    summary = {
        'depth': depth,
        'legacy_candidates': legacy_stats['candidates'],
        'classic_legacy_terms': classic_terms,
        'classic_legacy_mean_terms': float(depth),
        'streaming_legacy_mean_terms': mean_terms(legacy_stats),
        'canonical_candidates': canonical_stats['candidates'],
        'canonical_terms': canonical_stats['terms_extracted'],
        'canonical_mean_terms': mean_terms(canonical_stats),
        'aborted_zero': canonical_stats['aborted_zero'],
        'aborted_threshold': canonical_stats['aborted_threshold'],
        'aborted_exception': canonical_stats['aborted_exception'],
        'surviving': canonical_stats['candidates'] - canonical_stats['aborted_zero']
        - canonical_stats['aborted_threshold'] - canonical_stats['aborted_exception'],
        'terms_saved': classic_terms - canonical_stats['terms_extracted'],
    }
    summary['frac_aborted'] = (summary['aborted_zero'] + summary['aborted_threshold']) / max(
        canonical_stats['candidates'], 1)
    summary['terms_saved_frac'] = 1.0 - canonical_stats['terms_extracted'] / max(classic_terms, 1)
    if do_print:
        print('  candidates: legacy %d, new %d (fewer distinct LHS functions)' % (
            summary['legacy_candidates'], summary['canonical_candidates']))
        print('  early abort: %d zero-term, %d over-threshold, %d exception -> %.1f%% aborted'
              % (summary['aborted_zero'], summary['aborted_threshold'],
                 summary['aborted_exception'], 100 * summary['frac_aborted']))
        print('  terms extracted: classic legacy %d (mean %.2f of %d), new %d (mean %.2f)'
              % (classic_terms, summary['classic_legacy_mean_terms'], depth,
                 canonical_stats['terms_extracted'], summary['canonical_mean_terms']))
        print('  -> %.1f%% fewer extracted terms; legacy-settings streaming run mean %.2f'
              % (100 * summary['terms_saved_frac'], summary['streaming_legacy_mean_terms']))
    return summary


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def build_parser():
    parser = argparse.ArgumentParser(
        description='Benchmark the issue #34 exact-integer ESMA sieve (LHS canonicalization, '
                    'incremental multi-prime Berlekamp-Massey sieve, early abort).',
        epilog='The script only uses local computation - no network access.')
    parser.add_argument('--skip-lhs', action='store_true',
                        help='skip the legacy-vs-canonical LHS enumeration benchmark')
    parser.add_argument('--skip-search', action='store_true',
                        help='skip the full search benchmark')
    parser.add_argument('--quick', action='store_true',
                        help='skip the slow (poly_deg=1, coeff_lim=3) LHS configuration')
    parser.add_argument('--json-out', default=None,
                        help='write the raw measurements as JSON to this path')
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    report = {
        'environment': {
            'python': sys.version.split()[0],
            'sympy': sympy.__version__,
            'mpmath': mpmath.__version__,
            'platform': platform.platform(),
            'processor': platform.processor(),
        },
        'lhs': None,
        'search': None,
        'early_abort': None,
    }
    print('=' * 100)
    print('Issue #34 benchmark - exact-integer ESMA sieve')
    print('=' * 100)
    print('environment: python %s, sympy %s, mpmath %s, %s'
          % (report['environment']['python'], report['environment']['sympy'],
             report['environment']['mpmath'], report['environment']['platform']))
    print()

    if not args.skip_lhs:
        configs = DEFAULT_LHS_CONFIGS
        if args.quick:
            configs = tuple(config for config in configs if config != (1, 3))
        print('[1] LHS enumeration: legacy (sympy.simplify) vs canonical (exact integers)')
        report['lhs'] = benchmark_lhs_enumeration(configs)
        times = [record['legacy_time'] for record in report['lhs']]
        canonical_times = [record['canonical_time'] for record in report['lhs']]
        print('  totals: legacy %s, canonical %s (%.0fx speed-up), all function sets equal: %s'
              % (format_seconds(sum(times)), format_seconds(sum(canonical_times)),
                 sum(times) / sum(canonical_times),
                 all(record['same_function_set'] for record in report['lhs'])))
        print()

    if not args.skip_search:
        print('[2] Full search: e, cycle_range (2,2), poly_deg 1, coeff_lim 2, depth 105')
        search = benchmark_search()
        report['search'] = {key: {k: v for k, v in value.items() if k != 'verified_signature'}
                            for key, value in search.items() if key != 'verified_identical'}
        report['search']['verified_identical'] = search['verified_identical']
        print()
        print('[3] Early-abort effectiveness')
        report['early_abort'] = summarise_early_abort(search['legacy'], search['canonical'],
                                                      SEARCH_SETTINGS['depth'])
        print()

    failures = []
    if report['lhs'] is not None:
        for record in report['lhs']:
            if not record['same_function_set']:
                failures.append('LHS function sets differ for %r' % ((record['poly_deg'],
                                                                      record['coeff_lim']),))
    if report['search'] is not None and not report['search']['verified_identical']:
        failures.append('verified search results differ between legacy and new settings')
    if failures:
        print('FAILED:')
        for failure in failures:
            print('  - ' + failure)
    else:
        print('PASS: canonical LHS covers the same functions; legacy and new searches produce '
              'identical verified results.')
    print('=' * 100)

    if args.json_out:
        with open(args.json_out, 'w', encoding='utf-8') as handle:
            json.dump(report, handle, indent=2, default=str)
        print('raw measurements written to %s' % args.json_out)
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
