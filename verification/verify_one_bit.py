#!/usr/bin/env python3
"""Verify permutation-symmetric binary work extraction for iid passive qutrits.

Finite-n population weights, Schur multiplicities, sorting costs and message
probabilities are integer-exact prior to evaluating the reset entropy.
The distinct-population limit includes an analytic bound for the omitted tail.
"""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, factorial, lgamma, log, log1p


POPULATIONS = ((3, 1, 1), (30, 13, 7))
TEMPERATURES = (0.0, 0.5, 1.0, 2.0)


def schur_blocks(n, population):
    """Return sector sort inputs and the input energy above the sector floors."""
    powers = [[p**k for k in range(n + 1)] for p in population]
    factorials = [factorial(k) for k in range(n + 3)]
    blocks = []
    input_numerator = 0
    floor_numerator = 0
    for c in range(n // 3 + 1):
        for b in range(c, (n - c) // 2 + 1):
            a = n - b - c
            multiplicity = (
                factorials[n] * (a - b + 1) * (a - c + 2) * (b - c + 1)
                // (factorials[a + 2] * factorials[b + 1] * factorials[c])
            )
            ground = b + 2 * c
            energies = Counter()
            weights = Counter()
            for upper in range(b, a + 1):
                for lower in range(c, b + 1):
                    n2 = n - upper - lower
                    for n0 in range(lower, upper + 1):
                        n1 = n - n0 - n2
                        energy = n1 + 2 * n2
                        weight = powers[0][n0] * powers[1][n1] * powers[2][n2]
                        energies[energy - ground] += 1
                        weights[weight] += 1
                        input_numerator += multiplicity * weight * energy
            dimension = (a - b + 1) * (a - c + 2) * (b - c + 1) // 2
            assert sum(energies.values()) == sum(weights.values()) == dimension
            floor_numerator += multiplicity * ground * sum(w * count for w, count in weights.items())
            blocks.append((multiplicity, sorted(energies.items()), sorted(weights.items(), reverse=True)))
    denominator = sum(population) ** n
    assert sum(mult * sum(count for _, count in weights) for mult, _, weights in blocks) == 3**n
    assert sum(mult * sum(w * count for w, count in weights) for mult, _, weights in blocks) == denominator
    if n:
        expected_input = n * (population[1] + 2 * population[2]) * sum(population) ** (n - 1)
        assert input_numerator == expected_input
    return blocks, input_numerator - floor_numerator


def sort_cost(energies, weights, offset=None):
    """Return unshifted energy and bit-1 mass for a rank assignment.

    Offset d represents the open interval (d, d+1) between integer crossings.
    With no offset there is a single energy ladder and no bit.
    """
    source = list(weights)
    if offset is None:
        targets = [(e, 0, count) for e, count in energies]
    else:
        targets = [
            (e, bit, count)
            for _, e, bit, count in sorted(
                (2 * e + bit * (2 * offset + 1), e, bit, count)
                for e, count in energies
                for bit in (0, 1)
            )
        ]
    target_index = 0
    energy, bit, available = targets[target_index]
    cost = 0
    message_mass = 0
    for weight, remaining in source:
        while remaining:
            if not available:
                target_index += 1
                energy, bit, available = targets[target_index]
            used = min(remaining, available)
            cost += used * weight * energy
            message_mass += used * weight * bit
            available -= used
            remaining -= used
    return cost, message_mass


def best_gain(zero, candidates, scale, temperature):
    """Maximize gain over all open intervals and their endpoints."""
    best = (0.0, 0.0, float("inf"))
    for offset, energy, mass in candidates:
        q = float(mass * scale)
        c = float((zero - energy) * scale)
        if temperature == 0 or q >= 0.5:
            shift = offset
        elif not q:
            shift = offset + 1
        else:
            preferred = temperature * (log1p(-q) - log(q))
            shift = min(offset + 1, max(offset, preferred))
        reset_dual = temperature * log1p(exp(-shift / temperature)) if temperature else 0.0
        gain = c - shift * q - reset_dual
        if gain > best[0]:
            best = (gain, q, shift)
    return best


def finite(n, population):
    blocks, input_above_floor = schur_blocks(n, population)
    denominator = sum(population) ** n
    zero = sum(mult * sort_cost(energies, weights)[0] for mult, energies, weights in blocks)
    span = max(energies[-1][0] for _, energies, _ in blocks)
    candidates = []
    for offset in range(span):
        energy, mass = 0, 0
        for mult, energies, weights in blocks:
            block_energy, block_mass = sort_cost(energies, weights, offset)
            energy += mult * block_energy
            mass += mult * block_mass
        candidates.append((offset, energy, mass))
    best = [best_gain(zero, candidates, Fraction(1, denominator), temperature) for temperature in TEMPERATURES]
    if n <= 2:
        check_subsets(blocks, zero, denominator, best)
    return (input_above_floor - zero) / denominator, zero / denominator, best


def entropy(probability):
    if probability in (0, 1):
        return 0.0
    return -probability * log(probability) - (1 - probability) * log1p(-probability)


def check_subsets(blocks, zero, denominator, best):
    """Independently enumerate all input-eigenvector partitions when n<=2."""
    assignments = []
    for mult, energy_counts, weight_counts in blocks:
        energies = [energy for energy, count in energy_counts for _ in range(count)]
        weights = [weight for weight, count in weight_counts for _ in range(count)]
        block = []
        for mask in range(2 ** len(weights)):
            branches = (
                [weight for i, weight in enumerate(weights) if (mask >> i) & 1 == bit]
                for bit in (0, 1)
            )
            left, right = branches
            cost = sum(e * w for e, w in zip(energies, left))
            cost += sum(e * w for e, w in zip(energies, right))
            block.append((mult * cost, mult * sum(right)))
        assignments.append(block)
    attained = [0.0] * len(TEMPERATURES)
    for combination in product(*assignments):
        energy = sum(e for e, _ in combination)
        mass = sum(m for _, m in combination)
        gross = (zero - energy) / denominator
        reset_entropy = entropy(mass / denominator)
        for index, temperature in enumerate(TEMPERATURES):
            attained[index] = max(attained[index], gross - temperature * reset_entropy)
    assert all(abs(gain - result[0]) < 1e-12 for gain, result in zip(attained, best))


def strict_prefix(cutoff):
    """Use precisely the descending population prefix with a^u b^v >= b^M.

    Here a=13/30, b=7/13 and u=i+k, v=j+k for PBW triples (i,j,k).
    Both root costs -log(a), -log(b) lie between -log(b) and -2log(b).
    Thus the energy assigned by one-branch sorting for a source term is
    bounded by 2(u+v). It dominates the shifted two-branch cost termwise.
    """
    a, b = Fraction(13, 30), Fraction(7, 13)
    assert b * b < a < b
    normalizer = (1 - a) * (1 - b) * (1 - a * b)
    denominator = (30 * 13) ** cutoff
    cutoff_weight = 7**cutoff * 30**cutoff
    powers = [[p**k for k in range(2 * cutoff + 1)] for p in (7, 13, 30)]
    weights = Counter()
    omitted_cost = 0
    for u in range(cutoff + 1):
        for v in range(cutoff - u + 1):
            numerator = powers[1][cutoff + u - v] * powers[0][v] * powers[2][cutoff - u]
            multiplicity = min(u, v) + 1
            if numerator >= cutoff_weight:
                weights[numerator] += multiplicity
            else:
                omitted_cost += 2 * (u + v) * numerator * multiplicity
    h = cutoff + 1
    ratio = b * Fraction((h + 1) * (h + 3) ** 2, h * (h + 2) ** 2)
    assert ratio < 1
    # D_h = floor((h+2)^2/4) counts triples with i+j+2k=h.
    # The ratio of consecutive majorant terms decreases with h.
    unenumerated_cost = Fraction(h * (h + 2) ** 2, 2) * b**h / (1 - ratio)
    bound = normalizer * (Fraction(omitted_cost, denominator) + unenumerated_cost)
    energies = [(h, (h + 2) ** 2 // 4) for h in range(cutoff + 1)]
    sources = sorted(weights.items(), reverse=True)
    assert sum(weights.values()) <= sum(count for _, count in energies)
    zero, _ = sort_cost(energies, sources)
    candidates = [(d, *sort_cost(energies, sources, d)) for d in range(cutoff)]
    scale = normalizer / denominator
    return zero, candidates, scale, bound


def strict_limit(cutoff):
    zero, candidates, scale, bound = strict_prefix(cutoff)
    best = [best_gain(zero, candidates, scale, temperature) for temperature in TEMPERATURES]
    return float(zero * scale), float(bound), best


def certify_strict_zero_at_two():
    """Certify the zero-gain limit at κ=2 using rational arithmetic."""
    threshold = 160
    zero, candidates, scale, tail = strict_prefix(200)
    # On [d,d+1], gross dual gain decreases and reset charge decreases.
    # Compare the gross value at d with a lower reset bound at d+1.
    for d, energy, mass in candidates[:threshold]:
        upper_gain = (zero - energy - d * mass) * scale + tail
        x = Fraction(3, 5) ** (d + 1)
        lower_charge = 2 * (x - x**2 / 2 + x**3 / 3 - x**4 / 4)
        assert upper_gain < lower_charge, d

    # If t belongs to [K,K+1), bound possible gain from score bins
    # s/(-log b) in [K+r, K+r+1) by
    # z b^K sum_{r>=0} (r+1)(K+r+3)^3 b^r.
    # Use (K+r+3)^3 <= (K+3)^3 exp(3r/(K+3)) and
    # exp(3/(K+3)) <= (K+3)/K. Reset charge >= (3/5)^(K+1).
    a, b = Fraction(13, 30), Fraction(7, 13)
    z = (1 - a) * (1 - b) * (1 - a * b)
    k = threshold
    exponential_ratio = Fraction(5, 3) * b
    prefactor = 1 - b * Fraction(k + 3, k)
    upper_ratio = z * Fraction(5, 3) * (k + 3) ** 3 * exponential_ratio**k / prefactor**2
    # Beyond the threshold the denominator increases and the numerator decreases.
    assert exponential_ratio * Fraction(k + 4, k + 3) ** 3 < 1
    assert upper_ratio < 1


def tie_coefficient():
    """Leading n^(1/6) coefficients for the tied populations (3,1,1)/5."""
    a = 1 / 3
    source = 0.0
    for r in range(100):
        lower = r * (r + 1) / 2
        upper = (r + 1) * (r + 2) / 2
        source += a**r * 0.75 * (upper ** (4 / 3) - lower ** (4 / 3))
    within_sector = 12 ** (1 / 3) * (1 - a) ** 2 * source
    gap_moment = 0.8 ** (1 / 6) * exp(lgamma(5 / 3) - lgamma(1.5))
    zero = within_sector * gap_moment
    return zero, zero * 2 ** (-1 / 3), zero * (1 - 2 ** (-1 / 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, nargs="+", default=[1, 2, 4, 8, 16, 32])
    parser.add_argument("--limit-cutoff", type=int, default=80)
    args = parser.parse_args()
    if any(n < 1 for n in args.n) or args.limit_cutoff < 10:
        parser.error("copy counts must be positive and the cutoff must be at least 10")
    header = "n, W0, E0−Eground, " + ", ".join(f"gain at κ={t:g}" for t in TEMPERATURES)
    for population in POPULATIONS:
        print("Population:", tuple(p / sum(population) for p in population))
        print(header)
        for n in args.n:
            work, zero, best = finite(n, population)
            print(f"{n}, {work:.10f}, {zero:.10f}, " + ", ".join(f"{result[0]:.10f}" for result in best))
    zero, bound, best = strict_limit(args.limit_cutoff)
    print(f"Strict limit E0−Eground interval: [{zero:.12f}, {zero + bound:.12f}]")
    print(f"Analytic truncation bound: {bound:.3e} (apart from floating-point arithmetic)")
    for temperature, (gain, q, shift) in zip(TEMPERATURES, best):
        print(f"κ={temperature:g}: gain in [{gain:.12f}, {gain + bound:.12f}], prefix q={q:.8g}, t={shift:.8g}")
    certify_strict_zero_at_two()
    print("The exact strict limiting gain at κ=2 is zero (rational certificate).")
    print("Tied n^(1/6) coefficients for residual E0, residual E1, and gain:")
    print(", ".join(f"{coefficient:.10f}" for coefficient in tie_coefficient()))


if __name__ == "__main__":
    main()
