#!/usr/bin/env python3
"""Independent probability and Monte Carlo checks; never reject unbounded trees.

The reference uses 250-digit partial fractions for the pure-death transition
matrix, independent of the production positive-term uniformization kernel.
Conditional occupation integrals supply expected waiting times, crown branch
length, and pairwise distance. Joint lineage counts test interval dependence.
"""

import argparse
from decimal import Decimal, localcontext
from functools import lru_cache
from io import StringIO
import itertools
import json
import math
from pathlib import Path

import numpy as np
from Bio import Phylo
from scipy import integrate, stats

import bounded_coalescent as backend


@lru_cache(None)
def coefficients(n, j, precision):
    with localcontext() as context:
        context.prec = precision
        rates = [Decimal(k * (k - 1) // 2) for k in range(j, n + 1)]
        numerator = math.prod(k * (k - 1) // 2 for k in range(j + 1, n + 1))
        result = []
        for rate in rates:
            denominator = math.prod(other - rate for other in rates if other != rate)
            result.append((rate, Decimal(numerator) / denominator))
        return tuple(result)


@lru_cache(maxsize=100000)
def transition(n, j, time, scale, precision=250):
    if time < 0 or j > n:
        return 0.0
    if time == 0:
        return float(n == j)
    with localcontext() as context:
        context.prec = precision
        tau = Decimal(str(time)) / Decimal(str(scale))
        probability = sum(coefficient * (-rate * tau).exp()
                          for rate, coefficient in coefficients(n, j, precision))
        return float(probability)


def cdf(n, time, scale):
    return transition(n, 1, time, scale)


def conditional_lineage_probability(n, k, time, lower, upper, scale):
    normalizer = cdf(n, upper, scale) - cdf(n, lower, scale)
    if k == 1:
        return max(0.0, cdf(n, min(time, upper), scale) - cdf(n, lower, scale)) / normalizer
    future = cdf(k, upper - time, scale) - (cdf(k, lower - time, scale) if time < lower else 0)
    return transition(n, k, time, scale) * future / normalizer


def expected_intervals(n, lower, upper, scale):
    expected = []
    for k in range(2, n + 1):
        integral = integrate.quad(
            lambda fraction: conditional_lineage_probability(n, k, fraction * upper, lower, upper, scale),
            0, 1, points=[lower / upper] if lower else None, epsabs=1e-10, epsrel=1e-9,
        )[0]
        expected.append(upper * integral)
    return np.array(expected)


def pilot_cases():
    parameters = list(itertools.product((4, 10, 25, 50), (5, 20, 50, 100), (100, 300, 1000), (1, 5, 10)))
    parameters += [(n, age, 10000, .3) for n, age in itertools.product((4, 10, 25, 50), (5, 20, 50, 100))]
    intervals = {"none": (0, 1), "broad": (.2, .9), "narrow": (.59, .60), "long_stem": (.05, .1)}
    return [dict(n=n, age=age, Ne=ne, g=g, scale=ne*g, lower=age*low, upper=age*high, kind=kind)
            for n, age, ne, g in parameters for kind, (low, high) in intervals.items()]


def validate_pilot(args):
    cases = pilot_cases()
    result = backend.run_backend(dict(mode="pilot", seed=20261201, cases=cases, count=args.pilot_draws),
                                 args.r_library, timeout=300)
    worst_relative = 0.0
    worst_row_sum = 0.0
    smallest_probability = 1.0
    lowest_acceptance_p = 1.0
    for case, actual in zip(cases, result["cases"]):
        row = np.asarray(actual["row"])
        assert actual["invalid"] == 0 and actual["min_time"] >= 0 and actual["max_crown"] <= case["upper"], case
        assert np.min(row) >= 0 and np.max(row) <= 1 + 1e-12, case
        row_error = abs(row.sum() - 1)
        assert row_error < 1e-11, (case, row_error)
        worst_row_sum = max(worst_row_sum, float(row_error))
        for j in {1, case["n"], max(2, case["n"] // 2), case["n"] - 1}:
            reference = transition(case["n"], j, case["upper"], case["scale"])
            if reference > 1e-280:
                relative = abs(row[j - 1] - reference) / reference
                assert relative < 1e-10, (case, j, relative)
                worst_relative = max(worst_relative, relative)
        probability = cdf(case["n"], case["upper"], case["scale"])
        smallest_probability = min(smallest_probability, probability)
        acceptance = (probability - cdf(case["n"], case["lower"], case["scale"])) / probability
        pvalue = stats.binomtest(actual["accepted"], args.pilot_draws, acceptance).pvalue
        assert pvalue > 1e-4 / len(cases), (case, pvalue)
        lowest_acceptance_p = min(lowest_acceptance_p, pvalue)
    # Independently increase precision in the most strongly conditioned case.
    difficult = min(cases, key=lambda x: cdf(x["n"], x["upper"], x["scale"]))
    high = transition(difficult["n"], 1, difficult["upper"], difficult["scale"], 350)
    low = transition(difficult["n"], 1, difficult["upper"], difficult["scale"], 250)
    assert abs(low - high) <= 1e-12 * high
    return dict(cases=len(cases), direct_draws=len(cases)*args.pilot_draws,
                maximum_relative_probability_error=worst_relative, maximum_row_sum_error=worst_row_sum,
                smallest_upper_bound_probability=smallest_probability,
                minimum_acceptance_binomial_pvalue=lowest_acceptance_p,
                higher_precision_case=difficult, reference_precisions=[250, 350], backend=result["metadata"])


def sample_case(n, scale, lower, upper, count, seed, args):
    # Using g=1 here isolates the numerical time scale; the pilot covers Ne/g pairs.
    contract = backend.validate_constraints(n, scale, 1, upper, (0, upper-lower))
    request = dict(contract, mode="sample", seed=seed, count=count, max_attempts=max(10000, count*1000))
    result = backend.run_backend(request, args.r_library, timeout=300)
    draws = result.pop("draws")
    times = np.array([np.atleast_1d(draw["coalescence_times_years"]) for draw in draws])
    intervals = np.diff(np.column_stack((np.zeros(count), np.sort(times, axis=1))), axis=1)[:, ::-1]
    return draws, intervals, result


def mean_check(observed, expected, label):
    mean = float(np.mean(observed))
    standard_error = float(np.std(observed, ddof=1) / np.sqrt(len(observed)))
    z = abs(mean - expected) / standard_error if standard_error else 0.0
    assert z < 6, (label, mean, expected, standard_error, z)
    return dict(mean=mean, expected=float(expected), standard_error=standard_error, z=z)


def validate_distribution(n, scale, lower, upper, count, seed, args):
    draws, intervals, metadata = sample_case(n, scale, lower, upper, count, seed, args)
    crowns = intervals.sum(axis=1)
    assert np.all(crowns >= lower) and np.all(crowns <= upper)
    normalizer = cdf(n, upper, scale) - cdf(n, lower, scale)
    points = np.linspace(lower, upper, 31)
    expected_cdf = np.array([(cdf(n, point, scale) - cdf(n, lower, scale)) / normalizer for point in points])
    actual_cdf = np.array([np.mean(crowns <= point) for point in points])
    # DKW, with a union allowance for up to 400 distribution checks.
    tolerance = math.sqrt(math.log(2 * 400 / 1e-4) / (2 * count))
    error = float(np.max(np.abs(expected_cdf - actual_cdf)))
    assert error < tolerance, (n, scale, lower, upper, error, tolerance)
    acceptance = normalizer / cdf(n, upper, scale)
    proposals = metadata["bounded_draw_proposals"]
    expected_proposals = count / acceptance
    proposal_sd = math.sqrt(count * (1-acceptance)) / acceptance
    assert abs(proposals-expected_proposals) <= 6*proposal_sd + 1
    summary = dict(n=n, scale=scale, lower=lower, upper=upper, count=count,
                   root_cdf_maximum_error=error, simultaneous_cdf_tolerance=tolerance,
                   predicted_acceptance=acceptance, proposals=proposals,
                   expected_proposals=expected_proposals, proposal_standard_deviation=proposal_sd)
    if n == 2:
        # Analytic truncated exponential, evaluated without subtracting near ones.
        analytic = -np.expm1(-(points-lower)/scale) / -np.expm1(-(upper-lower)/scale)
        assert np.max(np.abs(analytic-expected_cdf)) < 1e-11
        transformed = -np.expm1(-(crowns-lower)/scale) / -np.expm1(-(upper-lower)/scale)
        ks = stats.kstest(transformed, "uniform")
        assert ks.statistic < tolerance
        summary["analytic_two_tip_ks"] = dict(statistic=float(ks.statistic), pvalue=float(ks.pvalue))
    if n in (4, 10):
        expected = expected_intervals(n, lower, upper, scale)
        summary["interval_means"] = [mean_check(intervals[:, k-2], expected[k-2], f"T{k}") for k in range(2,n+1)]
        summary["crown_mean"] = mean_check(crowns, float(expected.sum()), "crown")
        lengths = intervals @ np.arange(2,n+1)
        summary["total_crown_branch_length"] = mean_check(lengths, float(expected @ np.arange(2,n+1)), "branch length")
        # Two past dates, both below the lower cutoff when it is positive.
        t2 = .6*lower if lower else .4*upper
        t1 = .5*t2
        times = np.sort(np.array([np.atleast_1d(draw["coalescence_times_years"]) for draw in draws]), axis=1)
        first = n - np.sum(times <= t1, axis=1)
        second = n - np.sum(times <= t2, axis=1)
        max_joint_z = 0.0
        for a in range(1,n+1):
            for b in range(1,a+1):
                future = cdf(b, upper-t2, scale) - (cdf(b,lower-t2,scale) if lower else 0)
                probability = transition(n,a,t1,scale)*transition(a,b,t2-t1,scale)*future/normalizer
                observed = int(np.sum((first == a) & (second == b)))
                pvalue = stats.binomtest(observed, count, min(1.0, probability)).pvalue
                assert pvalue > 1e-4/400, ("joint lineage counts", a,b,observed,probability,pvalue)
                if 0 < probability < 1:
                    max_joint_z = max(max_joint_z, abs(observed-count*probability)/math.sqrt(count*probability*(1-probability)))
        summary["maximum_joint_lineage_count_z"] = max_joint_z
        pair_distances, first_pairs, balanced = [], [], 0
        for draw in draws:
            tree = Phylo.read(StringIO(draw["newick"]), "newick")
            assert len(tree.get_terminals()) == n
            assert all(len(clade.clades) == 2 for clade in tree.get_nonterminals())
            assert all(clade.branch_length is not None and clade.branch_length >= 0 for clade in tree.find_clades())
            tip_depths = [tree.distance(tree.root, tip) + tree.root.branch_length for tip in tree.get_terminals()]
            np.testing.assert_allclose(tip_depths, upper, rtol=1e-12, atol=0)
            pair_distances.append(tree.distance("1", "2"))
            heights = {clade: tree.distance(tree.root, clade) for clade in tree.get_nonterminals()}
            first_node = max(heights, key=heights.get)
            first_pairs.append(tuple(sorted(tip.name for tip in first_node.get_terminals())))
            if n == 4 and all(len(child.get_terminals()) == 2 for child in tree.root.clades):
                balanced += 1
        distinct = np.array([(k-1)*(n+1)/((k+1)*(n-1)) for k in range(2,n+1)])
        summary["pairwise_distance"] = mean_check(pair_distances, float(2*distinct@expected), "pair distance")
        pair_cdf_error = 0.0
        for time in points:
            predicted = 0.0
            for k in range(1,n+1):
                pair_distinct = (k-1)*(n+1)/((k+1)*(n-1))
                predicted += (1-pair_distinct)*conditional_lineage_probability(n,k,float(time),lower,upper,scale)
            pair_cdf_error = max(pair_cdf_error, abs(np.mean(np.array(pair_distances) <= 2*time)-predicted))
        assert pair_cdf_error < tolerance
        summary["pairwise_distance_cdf_maximum_error"] = pair_cdf_error
        pair_probability = 1/math.comb(n,2)
        minimum_p = 1.0
        for pair in itertools.combinations(map(str,range(1,n+1)),2):
            frequency = first_pairs.count(tuple(sorted(pair)))
            pvalue = stats.binomtest(frequency,count,pair_probability).pvalue
            assert pvalue > 1e-4/400
            minimum_p = min(minimum_p,pvalue)
        summary["first_merger_pair_minimum_binomial_pvalue"] = minimum_p
        if n == 4:
            pvalue = stats.binomtest(balanced,count,1/3).pvalue
            assert pvalue > 1e-4/400
            summary["balanced_topology"] = dict(count=balanced,expected=count/3,pvalue=pvalue)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws",type=int,default=3000)
    parser.add_argument("--pilot-draws",type=int,default=20)
    parser.add_argument("--r-library",default=None)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    report = dict(reference="250-digit independent pure-death partial fractions; 350-digit difficult-case cross-check")
    report["pilot"] = validate_pilot(args)
    print("Passed 640-case numerical and direct-sampling pilot",flush=True)
    settings = [(2,3000,0,5),(2,3000,3,4),(2,1,0,100),(4,3000,0,5),
                (4,100,30,40),(10,3000,0,5),(10,100,59,60),(25,3000,2.5,5),
                (50,3000,0,.5),(50,10000,2.95,3)]
    report["distributions"] = []
    for index, (n,scale,lower,upper) in enumerate(settings):
        result=validate_distribution(n,scale,lower,upper,args.draws,20261202+index,args)
        report["distributions"].append(result)
        print(f"Passed distribution n={n}, c={scale}, crown=[{lower},{upper}]",flush=True)
    # An effectively unbounded limit tests the haploid clock and exponential waits.
    _, intervals, _ = sample_case(4,3,0,300,args.draws,20261220,args)
    report["unconditioned_limit"] = dict(
        expected_crown_height=2*3*(1-1/4),
        crown=mean_check(intervals.sum(axis=1),4.5,"unconditioned crown"),
        waiting_times=[mean_check(intervals[:,k-2],3/math.comb(k,2),f"unconditioned T{k}") for k in range(2,5)],
    )
    report["status"] = "passed"
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2)+"\n")
    print("Wrote "+str(args.output),flush=True)


if __name__ == "__main__":
    main()
