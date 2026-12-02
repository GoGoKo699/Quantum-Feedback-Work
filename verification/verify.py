"""Reproduce finite checks for feedback work using only the Python standard library.

Run from the repository root with `python3 verification/verify.py`.
"""

from fractions import Fraction
from itertools import accumulate, permutations, product
from math import comb, exp, fsum, isclose, log, log1p, pi, sqrt
from random import Random


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def equal_float(actual, expected, message):
    require(isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-10),
            f"{message}: {actual!r} != {expected!r}")


def record_masses(populations, dimension, labels):
    return tuple(
        fsum(populations[label * dimension:(label + 1) * dimension])
        for label in range(labels)
    )


def reset_entropy(masses):
    return -fsum(mass * log(mass) for mass in masses if mass > 0)


def position_populations(weights, slot_count, slots):
    table = [0.0] * slot_count
    for weight, slot in zip(weights, slots):
        table[slot] = weight
    return table


def haar_columns(rows, columns, rng):
    """Obtain a random complex isometry via Gram-Schmidt on Gaussian columns."""
    orthogonal = []
    for _ in range(columns):
        sample = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(rows)]
        for previous in orthogonal:
            overlap = sum(q.conjugate() * x for q, x in zip(previous, sample))
            sample = [x - overlap * q for q, x in zip(previous, sample)]
        norm = sqrt(fsum(abs(x) ** 2 for x in sample))
        orthogonal.append([x / norm for x in sample])
    return orthogonal


def verify_finite_case(weights, energies, labels, rng):
    dimension = len(energies)
    slot_energies = energies * labels
    slots = len(slot_energies)
    reset_prices = (0.0, 0.1, 0.7, 2.0)
    ladder_slots = sorted(range(slots), key=slot_energies.__getitem__)
    gross_populations = position_populations(weights, slots, ladder_slots)
    gross_energy = fsum(w * slot_energies[i] for w, i in zip(weights, ladder_slots))

    thresholds = sorted(set(energies))
    threshold_slots = [
        [index for index, energy in enumerate(slot_energies) if energy <= threshold]
        for threshold in thresholds
    ]
    gross_cdf = [fsum(gross_populations[index] for index in indices)
                 for indices in threshold_slots]

    all_slot_costs = [float("inf")] * len(reset_prices)
    for placement in permutations(range(slots), len(weights)):
        populations = position_populations(weights, slots, placement)
        energy = fsum(weight * slot_energies[index]
                      for weight, index in zip(weights, placement))
        entropy = reset_entropy(record_masses(populations, dimension, labels))
        for i, price in enumerate(reset_prices):
            all_slot_costs[i] = min(all_slot_costs[i], energy + price * entropy)
        for indices, bound in zip(threshold_slots, gross_cdf):
            require(fsum(populations[index] for index in indices) <= bound + 1e-12,
                    "replicated ladder did not maximize an energy CDF value")
    equal_float(all_slot_costs[0], gross_energy, "replicated ladder gross optimum")

    # Enumerate physical Schmidt bins independently of the slot assignments.
    # Sorting within one bin preserves its record mass and minimizes its energy.
    bin_costs = [float("inf")] * len(reset_prices)
    marginals = set()
    for assignment in product(range(labels), repeat=len(weights)):
        bins = [tuple(w for w, label in zip(weights, assignment) if label == current)
                for current in range(labels)]
        masses = tuple(fsum(battery_bin) for battery_bin in bins)
        marginals.add(masses)
        energy = fsum(w * energy for battery_bin in bins
                      for w, energy in zip(battery_bin, energies))
        entropy = reset_entropy(masses)
        for i, price in enumerate(reset_prices):
            bin_costs[i] = min(bin_costs[i], energy + price * entropy)

    for price, slot_cost, bin_cost in zip(reset_prices, all_slot_costs, bin_costs):
        equal_float(slot_cost, bin_cost, f"Schmidt-bin optimum at reset price {price}")
        if price > 0:
            # The entropy infimum can be restricted here to marginals of
            # passive vertices, which are exactly the enumerated Schmidt bins.
            shifted_cost = min(
                fsum(weight * slot for weight, slot in zip(weights, sorted(
                    energy - price * log(q)
                    for q in guess if q > 0 for energy in energies
                )))
                for guess in marginals
            )
            equal_float(slot_cost, shifted_cost, f"shifted ladder at reset price {price}")

    permitted_prefixes = list(accumulate(weights + [0.0] * (slots - len(weights))))
    for _ in range(20):
        columns = haar_columns(slots, len(weights), rng)
        populations = [fsum(weight * abs(column[index]) ** 2
                            for weight, column in zip(weights, columns))
                       for index in range(slots)]
        prefixes = list(accumulate(sorted(populations, reverse=True)))
        equal_float(prefixes[-1], 1.0, "isometry population normalization")
        require(all(actual <= bound + 1e-10
                    for actual, bound in zip(prefixes, permitted_prefixes)),
                "isometry populations not majorized by the padded spectrum")
        energy = fsum(w * h for w, h in zip(populations, slot_energies))
        entropy = reset_entropy(record_masses(populations, dimension, labels))
        require(all(energy + price * entropy >= lower_bound - 1e-10
                    for price, lower_bound in zip(reset_prices, bin_costs)),
                "an isometry outperformed the Schmidt-bin optimum")


def verify_finite_models():
    rng = Random(20261202)
    count = 0
    for dimension in range(1, 5):
        for labels in range(1, 4):
            for rank in range(1, dimension + 1):
                for _ in range(2):
                    integers = sorted((rng.randint(1, 7) for _ in range(rank)), reverse=True)
                    weights = [value / sum(integers) for value in integers]
                    energies = sorted(rng.randint(-3, 5) for _ in range(dimension))
                    verify_finite_case(weights, energies, labels, rng)
                    count += 1
    print(f"Finite models: {count} enumerations and {20 * count} complex isometries passed")


def hamming_rank(word, width):
    """Zero-based index in order of Hamming weight, then binary word."""
    remaining = word.bit_count()
    rank = sum(comb(width, lower) for lower in range(remaining))
    for tail in reversed(range(width)):
        if (word >> tail) & 1:
            rank += comb(tail, remaining)
            remaining -= 1
    return rank


def hamming_unrank(rank, width):
    """Return the binary word at zero-based index rank in Hamming order."""
    remaining = 0
    while rank >= comb(width, remaining):
        rank -= comb(width, remaining)
        remaining += 1
    word = 0
    for tail in reversed(range(width)):
        with_zero = comb(tail, remaining)
        if rank >= with_zero:
            rank -= with_zero
            remaining -= 1
            word |= 1 << tail
    return word


def rank_permutation(data, width):
    # Evaluate unrank into a clean register, clear the first register by
    # XOR with the inverse, then swap to return the clean register to zero.
    spare = hamming_unrank(data, width)
    data ^= hamming_rank(spare, width)
    return spare, data


def bell_gain(width, feedback_bits):
    remaining = 1 << (width - feedback_bits)
    energy_sum = 0
    for energy in range(width + 1):
        occupied = min(remaining, comb(width, energy))
        energy_sum += energy * occupied
        remaining -= occupied
        if not remaining:
            break
    return Fraction(width, 2) - Fraction(energy_sum, 1 << (width - feedback_bits))


def verify_bell_qubits():
    for width in range(1, 13):
        sorted_words = sorted(range(1 << width), key=lambda word: (word.bit_count(), word))
        for index, expected in enumerate(sorted_words):
            require(hamming_rank(expected, width) == index, "incorrect Hamming rank")
            require(rank_permutation(index, width) == (expected, 0),
                    "incorrect Hamming unrank or an uncleared register")

        for bits in range(width + 1):
            branch_size = 1 << (width - bits)
            prefix_shift = width - bits
            for outcome in range(1 << bits):
                prefix = outcome << prefix_shift
                # Outcome-dependent X flips send every branch to the same
                # consecutive integer ranks before the common permutation.
                branch = [rank_permutation((prefix | tail) ^ prefix, width)[0]
                          for tail in range(branch_size)]
                require(branch == sorted_words[:branch_size], "incorrect Bell branch support")
                gain = Fraction(width, 2) - Fraction(sum(word.bit_count() for word in branch),
                                                     branch_size)
                require(gain == bell_gain(width, bits), "incorrect Bell work gain")

    for width in range(1, 129):
        closed_form = Fraction(width * comb(width - 1, (width - 1) // 2), 1 << width)
        require(bell_gain(width, 1) == closed_form, "one-bit Bell formula")
    scaled = float(bell_gain(1024, 1)) / sqrt(1024)
    require(abs(scaled - 1 / sqrt(2 * pi)) < 1e-4, "one-bit Bell asymptotic coefficient")
    print(f"Bell work and clean Hamming permutation passed; n=1024 scaled gain {scaled:.9f}")


def gibbs_gain(width, labels, excitation_probability):
    """Exact gain at unit gap by intersecting the source and output rank shells."""
    require(0 < excitation_probability <= Fraction(1, 2), "Gibbs populations must be passive")
    shell_ends = list(accumulate(comb(width, energy) for energy in range(width + 1)))
    # All eigenvalues share the denominator q**width. On source shell s,
    # the numerator is a**s * (q-a)**(width-s).
    a = excitation_probability.numerator
    q = excitation_probability.denominator
    source = target = rank = payload = 0
    numerator = (q - a) ** width
    while source <= width:
        end = min(shell_ends[source], labels * shell_ends[target])
        payload += (end - rank) * target * numerator
        rank = end
        if rank == shell_ends[source]:
            source += 1
            if source <= width:
                numerator = numerator // (q - a) * a
        if rank == labels * shell_ends[target]:
            target += 1
    return width * excitation_probability - Fraction(payload, q ** width)


def verify_gibbs_qubits():
    for width in range(1, 8):
        ladder = sorted(word.bit_count() for word in range(1 << width))
        for probability in (Fraction(1, 4), Fraction(1, 3), Fraction(1, 2)):
            spectrum = [probability ** energy * (1 - probability) ** (width - energy)
                        for energy in ladder]
            for labels in range(1, 5):
                replicated = sorted(ladder * labels)
                brute = width * probability - sum(w * e for w, e in zip(spectrum, replicated))
                require(gibbs_gain(width, labels, probability) == brute,
                        "Gibbs shell intersections differ from rank enumeration")

    check = ((32, 0.4808739), (128, 0.4991818), (512, 0.4999998))
    for width, expected in check:
        gain = float(gibbs_gain(width, 2, Fraction(1, 4)))
        require(abs(gain - expected) < 1e-7, f"unexpected two-message Gibbs gain at n={width}")
        print(f"Gibbs qubits, p=1/4, M=2, n={width}: unit-gap gain {gain:.9f}")


def charged_two_label_gibbs(width, z, reset_price):
    """Optimize every finite shifted-ladder ordering at unit gap."""
    shell_sizes = [comb(width, energy) for energy in range(width + 1)]
    log_partition = log1p(z)
    shell_masses = [exp(log(size) + energy * log(z) - width * log_partition)
                    for energy, size in enumerate(shell_sizes)]

    def evaluate(offset):
        source_energy = 0
        left_in_source = 1
        gains = []
        second_label = []
        for first_energy in range(width + 1):
            # Offset k represents a difference of shifted energies strictly
            # between k and k+1. Use the first ladder to break endpoint ties.
            for label, output_energy in enumerate((first_energy, first_energy - offset)):
                if output_energy < 0:
                    continue
                free_slots = shell_sizes[output_energy]
                while free_slots and source_energy <= width:
                    used = min(free_slots, left_in_source)
                    mass = (used / shell_sizes[source_energy]) * shell_masses[source_energy]
                    gains.append(mass * (source_energy - output_energy))
                    if label:
                        second_label.append(mass)
                    free_slots -= used
                    left_in_source -= used
                    if not left_in_source:
                        source_energy += 1
                        if source_energy <= width:
                            left_in_source = shell_sizes[source_energy]
            if source_energy > width:
                break
        second_mass = fsum(second_label)
        net_gain = fsum(gains) - reset_price * reset_entropy((1 - second_mass, second_mass))
        return net_gain, second_mass, offset

    return max(evaluate(offset) for offset in range(width + 1))


def verify_charged_gibbs_qubits():
    z = exp(-2)
    reset_price = 0.4
    for width in (1, 2):
        energies = sorted(word.bit_count() for word in range(1 << width))
        weights = [z ** energy / (1 + z) ** width for energy in energies]
        dimension = len(energies)
        slots = energies * 2
        costs = []
        for placement in permutations(range(2 * dimension), dimension):
            table = position_populations(weights, 2 * dimension, placement)
            output_energy = fsum(weight * energy for weight, energy in zip(table, slots))
            entropy = reset_entropy(record_masses(table, dimension, 2))
            costs.append(output_energy + reset_price * entropy)
        brute_net_gain = width * z / (1 + z) - min(costs)
        equal_float(charged_two_label_gibbs(width, z, reset_price)[0], brute_net_gain,
                    "charged Gibbs orderings differ from the finite enumeration")

    cases = []
    for width in (32, 128, 512):
        net_gain, second_mass, offset = charged_two_label_gibbs(width, z, reset_price)
        cases.append((net_gain, second_mass, offset))
        print(f"Charged Gibbs qubits, z=e^-2, n={width}: net gain {net_gain:.9f}, "
              f"second-label mass {second_mass:.9f}, offset {offset}")
    net_gain, second_mass, offset = cases[-1]
    limiting_mass = z ** 2
    limiting_gain = limiting_mass * (2 + z / (1 - z)) - reset_price * reset_entropy(
        (1 - limiting_mass, limiting_mass)
    )
    require(offset == 1, "unexpected charged Gibbs ordering at n=512")
    require(abs(net_gain - limiting_gain) < 1e-3, "charged Gibbs limit check")
    require(abs(second_mass - limiting_mass) < 1e-3, "charged Gibbs label mass limit check")
    print(f"Charged lattice prediction: net gain {limiting_gain:.9f}, "
          f"second-label mass {limiting_mass:.9f}")


if __name__ == "__main__":
    verify_finite_models()
    verify_bell_qubits()
    verify_gibbs_qubits()
    verify_charged_gibbs_qubits()
