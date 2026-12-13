import os
import pickle
from time import time
import itertools
import mpmath
import sympy
from sympy import lambdify, Rational
from massey import slow_massey
from canonical_lhs import create_canonical_lhs_enumeration, canonical_pairs
from modular_bm import MultiPrimeBerlekampMassey, should_abort, reconstruct_integer_recurrence
from EfficientGCF import EfficientGCF
from ramanujan.utils.mobius import GeneralizedContinuedFraction
from ramanujan.utils.convergence_rate import calculate_convergence

"""
Some important terminology:
LFSR - Linear Feedback Shift Register. With initial conditions, it can represent a variety of sequences over any field.
       Form of the  output of Berlekamp–Massey algorithm. A finite LFSR indicates sequence has an underlying structure.
LHS - Some parametric function f(constant, coefficients). By default, rational functions with integer coefficients.
      However, any parametric function can be used by writing a fitting generator (See lhs_generators.py)

Exact-integer pipeline (issue #34)
----------------------------------
The search is a three step procedure (see SignedRcfEnumeration):
1) enumerate LHS rational functions x sign-periods (the domain);
2) for every candidate, extract the signed-RCF term sequence ``a_`` incrementally and run a
   streaming Berlekamp-Massey over several prime fields, aborting as soon as the candidate
   is provably hopeless (``0`` term, or running modular LFSR longer than a sound threshold);
3) validate survivors numerically to 100 decimal digits.

LHS enumeration is done by ``canonical_lhs.create_canonical_lhs_enumeration`` (exact integer
Stern-Brocot style canonical pairs, no per-candidate ``sympy.simplify``).  The modular
Berlekamp-Massey sieve lives in ``modular_bm`` and is a *superset-preserving* filter: it
can only drop candidates that provably cannot have a short integer recurrence.  The
legacy code path remains available (``lhs_enumeration='legacy'`` and/or
``primes=(prime,)`` and ``early_abort=False``).
"""

def clear_end_zeros(items):
    """
    removes zeros at end of list.
    This is sometime required when Massey output has zeros at the end.
    :param items: iterable.
    :return: list without the zeros in the end.
    """
    while items[-1] == 0:
        items.pop()


def create_series_from_shift_reg(poly_a, initials, n):
    """
    this is the reversed action to the massey algorithm.
    given a polynomial P as shift register, generate a series.
    series follows the following rule: A[n] = sum i=1 to deg(P): -(P[i] * A[n-i])
    :param poly_a: P(x) : same format as the massey algorithm output (expects poly_a[0] = 1)
    :param initials: starting conditions of the series. must be of length = deg(P)
    :param n: number of values to generate
    :return: series with length of n
    """
    assert ((len(poly_a) - len(initials)) == 1), 'There should be deg(poly) initial conditions'
    assert (len(poly_a) > 0) and (poly_a[0] == 1), 'Illegal polynomial - first coefficient must be 1'
    a_ = []
    for i in range(len(initials)):
        a_.append(initials[i])
    for i in range(len(a_), n):
        a_i = 0
        for j in range(1, len(poly_a)):
            a_i -= poly_a[j] * a_[i - j]
        a_.append(a_i)
    return a_


class SignedRcfEnumeration(object):

    def __init__(self, sym_constant, cycle_len_range, depth=100, coefficients_limit=None, poly_deg=None, min_deg=None,
                 prime=199, custom_enum=None, do_print=True, lhs_enumeration='canonical', primes=None,
                 early_abort=True, threshold=None, crt_confirm=False):
        """
        Initialize search engine.
        Basically, this is a 3 step procedure:
        1) Enumerates LHS symbolic expressions of functions of the constant, and non repeating sign periods.
        2) Iterates through domain. Streaming extraction + modular massey (with sound early abort). Checks if
           massey-pretty. Saves hits.
        3) Refine results - takes results from (2) and validate them to 100 decimal digits.
        Note that the structure of the enumeraion (and in fact of the problem), makes it possible to divide
        any domain to separate domains with respect to the signed periods, polynom degrees, but not the coefficients
        limit.
        Custom parametrized functions can be used. In that case the LHS enumeration must be generated externally
        (see lhs_generators.py).
        :param sym_constant: sympy constant
        :param cycle_len_range: range of lengths for the sign sequence's period.
        :param depth: Number of elements of a series to extract. Relates to length of typical LFSRs  of the consant.
        :param coefficients_limit: Range of coefficients for the rational function on the LHS.
        :param poly_deg: Maximum degree of numerator and denominator polynomials in the rational LHS.
        :param min_deg: Used to exclude lower degree numerator and denominator polynomials in rational LHS from search.
                       (Only enforced by the canonical LHS enumeration - the legacy code path has a historic bug
                       where the filter is always true; it is kept for backward compatibility.)
        :param prime: Prime number in use by the legacy Massey algorithm (kept for backward compatibility). It is
                      used as the single prime when ``primes`` is None and a non-default ``prime`` was requested.
        :param custom_enum: A ready-made enumeration that only requires substituting a variable 'x' with the constant.
        :param do_print: Print outputs (Used as False primarily for unit tests).
        :param lhs_enumeration: ``'canonical'`` (default) uses exact integer canonical LHS generation
                                (canonical_lhs module); ``'legacy'`` runs the historic sympy.simplify based
                                enumeration.
        :param primes: primes for the modular Massey sieve. ``None`` (default) means the multi-prime default
                       ``(199, 1000000007, 1000000009)`` (or ``(prime,)`` when a non-default ``prime`` was
                       passed, preserving historic behaviour). ``primes=(199,)`` reproduces the legacy search.
        :param early_abort: enable the sound early abort of hopeless candidates (see modular_bm module docstring).
                             Aborting never loses a result: the filter is superset-preserving.
        :param threshold: maximal LFSR length (linear complexity) admitted during the search. ``None`` (default)
                          means ``beauty_standard - 1 = depth//4 - 1``, which keeps the accept condition
                          ``len(lfsr polynomial) < beauty_standard`` unchanged.
        :param crt_confirm: when True, additionally reconstruct the integer recurrence from all primes (CRT) and
                            verify it exactly over Z before accepting a candidate. This can only *drop* candidates
                            whose modular LFSRs disagree / whose CRT recurrence does not verify; it can never add
                            or corrupt results. Disabled by default so results stay identical to legacy.
        """
        self.enum_dps = 500
        self.verify_dps = 1000
        self.coeff_lim = coefficients_limit
        if cycle_len_range is not None:
            self.min_cycle_len = cycle_len_range[0]
            self.max_cycle_len = cycle_len_range[1]
        self.poly_deg = poly_deg
        self.min_deg = min_deg
        self.const_sym = sym_constant
        try:
            self.const_val = lambdify((), sym_constant, modules="mpmath")
        except AttributeError:
            self.const_val = self.const_sym.mpf_val

        self.depth = depth
        self.beauty_standard = self.depth//4
        """
        'beauty standard' is a Threshold for the length of a sequence LFSR (Berlekamp–Massey output). Only extracted 
        sequences with shorter LFSR will be considered as a possible valuable result.
        """
        self.verify_depth = 1000
        self.prime = prime
        if lhs_enumeration not in ('canonical', 'legacy'):
            raise ValueError("lhs_enumeration must be 'canonical' or 'legacy'")
        self.lhs_enumeration = lhs_enumeration
        if primes is None:
            if prime == 199:
                primes = (199, 1000000007, 1000000009)
            else:
                primes = (prime,)
        self.primes = tuple(int(p) for p in primes)
        if not self.primes:
            raise ValueError('at least one prime is required')
        for p in self.primes:
            if p < 2:
                raise ValueError('primes must be integers >= 2')
        self.early_abort = early_abort
        self.threshold = (self.beauty_standard - 1) if threshold is None else threshold
        self.crt_confirm = crt_confirm
        self.custom_enum = custom_enum
        self.do_print = do_print
        self.search_stats = self._new_search_stats()

    @staticmethod
    def _new_search_stats():
        """Counters of the preliminary search (used by benchmark_issue34.py and diagnostics)."""
        return {
            'candidates': 0,
            'sign_periods_skipped': 0,
            'aborted_zero': 0,
            'aborted_threshold': 0,
            'aborted_exception': 0,
            'terms_extracted': 0,
            'accepted': 0,
            'crt_rejected': 0,
            'reached_verification': 0,
        }


    def create_sign_seq_enumeration(self):
        """
        Creates a list of all possible sign sequences.
        Uses either a pre defined dictionary or a function to skip redundancies.
        """
        sign_seqs = []
        for cyc_len in range(self.min_cycle_len, self.max_cycle_len+1):
            sign_seqs = sign_seqs + list(itertools.product([-1, 1], repeat=cyc_len))
        return sign_seqs

    def create_rational_symbol(self, numerator, denominator):
        """
        creates a symbolic expression of a rational expression: P(c)/Q(c). Where P,Q polynomials, and c is the constant.
        :param numerator: numerator polynomial coefficients where numerator[0] is the free coefficient.
        :param denominator: denominator polynomial coefficients where denominator[0] is the free coefficient.
        :return: sympy symbolic expression.
        """
        numer_deg = len(numerator) - 1
        denom_deg = len(denominator) - 1
        numer_sym = 0
        denom_sym = 0
        for i in range(numer_deg + 1):
            numer_sym += numerator[i]*(self.const_sym**i)
        for i in range(denom_deg + 1):
            denom_sym += denominator[i]*(self.const_sym**i)
        return numer_sym/denom_sym

    def create_rational_variations_enum(self):
        """
        Creates a list of all possible rational expressions for the LHS.
        Expressions saved as sympy-simplified, positive expressions to reduce redundancy.
        Additional checks are performed to exclude degenerated cases.

        With ``lhs_enumeration='canonical'`` (default) the enumeration is produced by
        ``canonical_lhs.create_canonical_lhs_enumeration``: exact integer canonical pairs,
        one expression per distinct rational function up to sign (i.e. up to the ``abs``
        used by the search), in breadth-first coefficient-height order.  No per-candidate
        symbolic simplification is performed.  With ``lhs_enumeration='legacy'`` the
        historic ``sympy.simplify`` based code path runs unchanged.
        """
        if self.do_print:
            print("Starting enumeration over LHS")
        if self.lhs_enumeration == 'legacy':
            return self._create_rational_variations_enum_legacy()
        start = time()
        min_degree = self.min_deg if self.min_deg is not None else 0
        expressions = create_canonical_lhs_enumeration(self.poly_deg, self.coeff_lim,
                                                       min_degree=min_degree, symbol=self.const_sym)
        if self.do_print:
            print("Canonical LHS enumeration produced {} distinct expressions.".format(len(expressions)))
            print("Took {} seconds".format(round(time() - start, 2)))
        return expressions

    def _create_rational_variations_enum_legacy(self):
        """
        Historic (buggy) LHS enumeration, kept for backward compatibility.

        Enumerates all raw coefficient pairs of length ``poly_deg+1`` (so the ``min_deg``
        filter ``len(numer) >= min_deg+1`` is always true - a documented bug), simplifies
        every candidate with ``sympy.simplify`` and deduplicates ``abs(simplified ratio)``.
        The resulting set can contain the same rational function several times with
        different sympy structure.
        """
        unsimplified = (2*self.coeff_lim + 1) ** (2*(self.poly_deg + 1))
        if self.do_print:
            print("Number of variations before simplification is: {}".format(unsimplified))
        start = time()
        coeffs = [i for i in range(-self.coeff_lim, self.coeff_lim+1)]
        if self.min_deg is not None:
            numerators = [list(numer) for numer in list(itertools.product(coeffs, repeat=self.poly_deg + 1))
                          if len(numer) >= self.min_deg+1]
            denominators = [list(denom) for denom in list(itertools.product(coeffs, repeat=self.poly_deg + 1))
                            if len(denom) >= self.min_deg+1]
        else:
            numerators = [list(numer) for numer in list(itertools.product(coeffs, repeat=self.poly_deg+1))]
            denominators = [list(denom) for denom in list(itertools.product(coeffs, repeat=self.poly_deg+1))]
        variations = itertools.product(numerators, denominators)
        expressions = set()
        cnt = 0
        mytimer= time()
        for var in variations:
            if ((cnt % 1000) == 0) and (cnt != 0) and self.do_print:
                print("{} variations took {} minutes".format(cnt, round((time()-mytimer)/60, 2)))
            cnt += 1
            numer = var[0]
            denom = var[1]
            if (denom == [0 for i in denom]) or (numer == [0 for i in numer]):
                continue
            var_sym = self.create_rational_symbol(numer, denom)
            var_sym = sympy.simplify(var_sym)
            if isinstance(var_sym, Rational):  # Simplified expression is a rational number (independant of constant).
                continue
            if abs(var_sym) not in expressions:
                expressions.add(abs(var_sym))
        if self.do_print:
            print("Finished enumerations. Took {}  seconds".format(round(time()-start, 2)))
        return expressions


    def find_signed_rcf_conj(self):
        """
        Builds the final domain.
        Iterates throgh the domain:
        extraction->massey->check->save.
        Additional checks are performed to exclude degenerated cases.
        If a generic enumeration is given will use it instead of enumerating.

        The extraction is *incremental* (issue #34): terms are produced one at a time by
        ``GeneralizedContinuedFraction.iter_from_irrational_constant`` and are fed into one
        streaming Berlekamp-Massey engine per prime.  The candidate is abandoned as soon as
        (a) a term is ``0`` (legacy discards such candidates), (b) any prime's running
        linear complexity exceeds ``self.threshold`` (sound early abort, see ``modular_bm``)
        or (c) the extraction raises ``ZeroDivisionError``.  Survivors are checked exactly
        as before: ``len(lfsr polynomial) < self.beauty_standard``.

        The saved tuple shape ``[lhs, sign_period, a_[:L], lfsr]`` is unchanged; ``lfsr`` is
        the Berlekamp-Massey polynomial of the *first* prime, exactly as the legacy code
        produced it with its single ``prime``.
        """
        self.search_stats = self._new_search_stats()
        stats = self.search_stats
        inter_results = []
        redundant_cycles = set()
        # Enumerate:
        if self.custom_enum is None:
            lhs = self.create_rational_variations_enum()
        else:
            if self.do_print:
                print("Substituting " + str(self.const_sym) + ' into generic LHS:')
            strt = time()
            lhs = [var.subs({sympy.symbols('x'): self.const_sym}) for var in self.custom_enum]
            if self.do_print:
                print("Took {} sec".format(time() - strt))
        sign_seqs = []
        for cyc_len in range(self.min_cycle_len, self.max_cycle_len + 1):
            sign_seqs = sign_seqs + list(itertools.product([-1, 1], repeat=cyc_len))
        domain_size = len(lhs) * len(sign_seqs)
        if self.do_print:
            print("De-Facto Domain Size is: {}\n Starting preliminary search...".format(domain_size))
        checkpoint = max(domain_size // 20, 5)
        count = 0
        start = time()
        # Iterate
        bad_variation = []
        last_var = None
        last_var_gen = None
        for instance in itertools.product(lhs, sign_seqs):
            count += 1
            stats['candidates'] += 1
            var, sign_period = instance[0], list(instance[1])
            if var == bad_variation:
                stats['sign_periods_skipped'] += 1
                continue
            bad_variation = []
            if ''.join([str(c) for c in sign_period]) in redundant_cycles:
                stats['sign_periods_skipped'] += 1
                continue
            # if this cycle was not redundant it renders some future cycles redundant:
            for i in range(2, (self.max_cycle_len // len(sign_period)) + 1):
                redun = sign_period * i
                redundant_cycles.add(''.join([str(c) for c in redun]))
            # consecutive instances share their LHS (product varies the sign period first)
            if var is not last_var:
                last_var = var
                last_var_gen = lambdify((), var, modules="mpmath")
            var_gen = last_var_gen
            seq_len = len(sign_period)
            if (count % checkpoint == 0) and (self.do_print):
                print("\n{}% of domain searched.".format(round(100 * count / domain_size, 2)))
                print("{} possible results found".format(len(inter_results)))
                print("{} minutes passed.\n".format(round((time() - start) / 60, 2)))
            b_ = (sign_period * ((self.depth // seq_len) + 1))  # Concatenate periods to form sequence.
            b_ = b_[:self.depth]  # Cut to proper size.
            terms = []
            engines = MultiPrimeBerlekampMassey(self.primes)
            aborted = False
            with mpmath.workdps(self.enum_dps):
                try:
                    for term in GeneralizedContinuedFraction.iter_from_irrational_constant(const_gen=var_gen, b_=b_):
                        if term == 0:
                            # legacy discards any candidate containing a zero term
                            stats['aborted_zero'] += 1
                            aborted = True
                            break
                        terms.append(term)
                        lengths = engines.update(term)
                        if self.early_abort and any(should_abort(length, self.threshold) for length in lengths):
                            stats['aborted_threshold'] += 1
                            aborted = True
                            break
                except ZeroDivisionError:
                    stats['aborted_exception'] += 1
                    if self.do_print:
                        print('lhs:')
                    sympy.pprint(var)
                    bad_variation = var
                    continue
            stats['terms_extracted'] += len(terms)
            if aborted:
                continue
            if len(terms) < self.depth:
                continue
            a_lfsr = list(engines.coefficients(0))
            clear_end_zeros(a_lfsr)
            if len(a_lfsr) < self.beauty_standard:
                if self.crt_confirm:
                    confirmed = reconstruct_integer_recurrence(terms, self.primes,
                                                              max_length=self.threshold)
                    if confirmed is None:
                        stats['crt_rejected'] += 1
                        continue
                stats['accepted'] += 1
                inter_results.append([var, sign_period, terms[:(len(a_lfsr)-1)], a_lfsr])
        stats['reached_verification'] = len(inter_results)
        return inter_results

    def verify_results(self, results):
        """
        Validate intermediate results to 100 digit precision
        If a numeric value appears multiple times, the first is kept as valid. The rest saved as recurring for later.
        """
        verified_results = []
        recurring_value_results = {}
        res_set = set()
        for res in results:
            var_gen = lambdify((), res[0], modules="mpmath")
            a_ = create_series_from_shift_reg(res[3], res[2], self.verify_depth)
            b_ = (res[1] * ((self.verify_depth // len(res[1])) + 1))
            b_ = b_[:self.verify_depth]
            gcf = EfficientGCF(a_, b_)
            with mpmath.workdps(self.verify_dps):
                lhs_str = mpmath.nstr(var_gen(), 100)
                rhs_val = gcf.evaluate()
                rhs_str = mpmath.nstr(rhs_val, 100)
                if rhs_str != lhs_str:
                    continue
                key = lhs_str
            if key not in res_set:
                res_set.add(key)
                verified_results.append(res)
                recurring_value_results[key] = []
            else:
                recurring_value_results[key].append(res)
                continue
        return verified_results, recurring_value_results

    def print_results(self, results, latex=True):
        """
        Print results in either unicode or LaTex.
        :param results: verified results.
        :param latex: LaTex printing flag.
        """
        for res_num, res in enumerate(results):
            var_sym = res[0]
            lfsr = res[3]
            cycle = res[1]
            initials = res[2]
            var_gen = lambdify((), var_sym, modules="mpmath")
            a_ = create_series_from_shift_reg(lfsr, initials, self.depth)
            b_ = (cycle * (self.depth // len(cycle)))[:self.depth]
            gcf = GeneralizedContinuedFraction(a_, b_)
            rate = calculate_convergence(gcf, lambdify((), var_sym, 'mpmath')())
            if not latex:
                print(str(res_num))
                print('lhs: ')
                sympy.pprint(var_sym)
                print('rhs :')
                gcf.print(8)
                print('lhs value: ' + mpmath.nstr(var_gen(), 50))
                print('rhs value: ' + mpmath.nstr(gcf.evaluate(), 50))
                print('a_n LFSR: {},\n With initialization: {}'.format(lfsr, initials))
                print('b_n period: ' + str(cycle))
                print("Converged with a rate of {} digits per term".format(mpmath.nstr(rate, 5)))
            else:
                equation = sympy.Eq(var_sym, gcf.sym_expression(5))
                print('\n\n' + str(res_num + 1) + '. $$ ' + sympy.latex(equation) + ' $$\n')
                print('$\\{a_n\\}$ LFSR: \\quad \\quad \\quad \\quad \\;' + str(lfsr))
                print('\n$\\{a_n\\}$ initialization: \\quad \\; ' + str(initials))
                print('\n$\\{b_n\\}$ Sequence period: \\! ' + str(cycle))
                print('\nConvergence rate: ${}$ digits per term\n\n'.format(mpmath.nstr(rate, 5)))

    def find_hits(self):
        """
        Use search engine to find results.
        :return: List of verified results, alongside a dictionary of similar results (of same numeric value).
        (The duplicates might prove useful later if we can find different sign series leading to different a series for
        same variation.)
        """
        with mpmath.workdps(self.enum_dps):
            start = time()
            # Search
            results = self.find_signed_rcf_conj()
            end = time()
            if self.do_print:
                print('That took {}s'.format(end - start))
        with mpmath.workdps(self.verify_dps):
            if self.do_print:
                print('Starting to verify results...')
            start = time()
            # Validate
            verified_results, recurring_value_results = self.verify_results(results)
            end = time()
            if self.do_print:
                print('{} results were verified.\nThat took {}'.format(len(verified_results), end - start))
            # Print if requested:
            if self.do_print:
                self.print_results(verified_results)
        return verified_results, recurring_value_results


def esma_search_wrapper(constant, custom_enum, poly_deg, coeff_lim,
                   cycle_range, min_deg, depth, out_dir=None, do_print=True,
                   lhs_mode='canonical', primes=None, early_abort=True, crt_confirm=False):
    """
    A Wrapper for searching using ESMA (currently without multiprocessing).
    :param constant: sympy constant
    :param custom_enum: A ready-made enumeration that only requires substituting a variable 'x' with the constant. (opt)
    :param poly_deg: Maximum degree of numerator and denominator polynomials in the rational LHS.
    :param coeff_lim: Range of coefficients for the rational function on the LHS.
    :param cycle_range: Range of lengths for the sign sequence's period.
    :param min_deg: Used to exclude lower degree numerator and denominator polynomials in rational LHS. (opt)
    :param depth: Number of elements of a series to extract. Relates to length of typical LFSRs  of the consant. (opt)
    :param out_dir: Path of director to save result binaries. (opt)
    :param do_print: Print outputs (Used as False primarily for unit tests). (opt)
    :param lhs_mode: 'canonical' (default, exact integer generation) or 'legacy' (sympy.simplify based). (opt)
    :param primes: primes for the modular Massey sieve; None means the multi-prime default. (opt)
    :param early_abort: use the sound early abort of hopeless candidates. (opt)
    :param crt_confirm: additionally require a CRT-reconstructed integer recurrence verified over Z. (opt)
    :return: A list of results of the form [lhs(sympy), sign_period, a_initialization, a_LFSR].
             Dictionary, maps strings of values to lists of recurring results sharing value. (result format as above).
    """
    if depth is not None:
        enum = SignedRcfEnumeration(sym_constant=constant, cycle_len_range=cycle_range, depth=depth,
                                    coefficients_limit=coeff_lim, poly_deg=poly_deg, min_deg=min_deg,
                                    custom_enum=custom_enum, do_print=do_print,
                                    lhs_enumeration=lhs_mode, primes=primes,
                                    early_abort=early_abort, crt_confirm=crt_confirm)
    else:
        enum = SignedRcfEnumeration(sym_constant=constant, cycle_len_range=cycle_range, coefficients_limit=coeff_lim,
                                    poly_deg=poly_deg, min_deg=min_deg, custom_enum=custom_enum, do_print=do_print,
                                    lhs_enumeration=lhs_mode, primes=primes,
                                    early_abort=early_abort, crt_confirm=crt_confirm)
    result_list, recurring_results_dict = enum.find_hits()
    if out_dir:
        path = out_dir
        if not os.path.isdir(path):
            os.makedirs(path)
        dup = '/'.join([path, 'recurring_by_value_0'])
        res = '/'.join([path, 'res_list_0'])
        i = 1
        while os.path.exists(res):
            res = res[:-1] + str(i)
            dup = dup[:-1] + str(i)
            i += 1
        with open(res, 'wb') as f:
            pickle.dump(result_list, f)
        with open(dup, 'wb') as f:
            pickle.dump(recurring_results_dict, f)
    return result_list, recurring_results_dict


if __name__ =='__main__':
    print("Keep it simple, use the API")
