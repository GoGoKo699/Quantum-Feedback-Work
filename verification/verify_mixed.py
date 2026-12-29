"""Finite diagnostics for the separable source. Python 3.10+, standard library."""
from itertools import product
from math import cos, isclose, log, pi, sin, sqrt

P, A, R = 0.99, 0.25, 0.125
V = 4 * P * (1 - P)
LAMBDA = 1 / (14 * ((1 + V) * log(1 + 1 / V) - 1))


def require(test):
    if not test:
        raise AssertionError("Mixed-source check failed")


def close(x, y, tol=1e-12):
    require(isclose(x, y, abs_tol=tol, rel_tol=tol))


def h(x):
    return -sum(t * log(t) for t in (x, 1 - x) if t > 0)


def d(x, y):
    return x * log(x / y) + (1 - x) * log((1 - x) / (1 - y))


def physical_source():
    """Construct C tensor B directly from the two hidden preparations."""
    rho = [[0.0] * 4 for _ in range(4)]
    for sign in [-1, 1]:
        c = [sqrt(P), sign * sqrt(1 - P)]
        q = A + sign * R
        for i, j, b in product(range(2), repeat=3):
            rho[2 * i + b][2 * j + b] += c[i] * c[j] * (q if b else 1 - q) / 2
    for i, j in product(range(2), repeat=2):
        close(sum(rho[2 * i + b][2 * j + b] for b in (0, 1)),
              [P, 1 - P][i] if i == j else 0)
    return rho


def steer(rho, effect):
    # Return both raw, unnormalized battery populations.
    pops = [sum(effect[i][j] * rho[2 * j + b][2 * i + b]
                for i, j in product(range(2), repeat=2)) for b in (0, 1)]
    return sum(pops), pops[1] / sum(pops)


def conditional_check(rho):
    s = 0.01
    off = s / (2 * sqrt(P * (1 - P)))
    # Scale the filtered matrix to be a valid effect.
    prob = 1 / (1 + off)
    weight, q = steer(rho, [[prob, off * prob], [off * prob, prob]])
    close(weight, prob)
    close(q, A + R * s)
    eig = (1 + sqrt((2 * P - 1) ** 2 + s ** 2)) / 2
    u = h(P) - h(eig)
    v = d(q, A)
    b = 100
    target = (h(q) + b * h(A)) / (b + 1)
    low, high = 0.0, 0.5
    for _ in range(70):
        mid = (low + high) / 2
        if h(mid) < target:
            low = mid
        else:
            high = mid
    close(h(mid), target)
    gain = log(3) * (q + b * A - (b + 1) * mid)
    close(gain, v - (b + 1) * d(mid, A))
    require(LAMBDA < .03 < 1 / 30 < .035 < gain / u < v / u)
    # An exact product tilt would charge the larger exponent -log(prob).
    require(gain / (-log(prob)) < .001)
    print(f"Adaptive bound {LAMBDA:.9f}, tilt {v/u:.9f}, "
          f"100 extra cells {gain/u:.9f}")


def adaptive_tree(rho):
    """Three local projective measurements, later bases depend on the past."""
    nodes = [(1.0, [])]
    for depth in range(3):
        new = []
        for idx, (weight, qs) in enumerate(nodes):
            angle = pi * (0.25 + (idx - depth) / 17)
            c, s = cos(angle), sin(angle)
            children = []
            for x, y in [(c, s), (-s, c)]:
                w, q = steer(rho, [[x*x, x*y], [x*y, y*y]])
                require(A - R <= q <= A + R)
                children.append((w, q))
                new.append((weight * w, qs + [q]))
            close(sum(w for w, q in children), 1)
            close(sum(w*q for w, q in children), A)
            require(sum(w * ((q - A) / R) ** 2 for w, q in children) <= V + 1e-12)
        nodes = new
    return nodes


def compression_check(rho):
    nodes = adaptive_tree(rho)
    joint = []
    for w, qs in nodes:
        row = []
        for bits in product(range(2), repeat=3):
            val = w
            for q, bit in zip(qs, bits):
                val *= q if bit else 1 - q
            row.append(val)
        joint.append(row)
    marginal = [sum(col) for col in zip(*joint)]
    for bits, q in zip(product(range(2), repeat=3), marginal):
        close(q, A ** sum(bits) * (1 - A) ** (3 - sum(bits)))
    ratios = []
    for mask in range(1, 255):
        rows = [[sum(row[x] for j, row in enumerate(joint) if (mask >> j) & 1 == bit)
                 for x in range(8)] for bit in (0, 1)]
        mi = sum(val * log(val / (sum(row) * marginal[x]))
                 for row in rows for x, val in enumerate(row))
        ratios.append(mi / h(sum(rows[1])))
    require(0 < max(ratios) < LAMBDA)
    print(f"{len(ratios)} binary compressions, largest information ratio "
          f"{max(ratios):.9f}")


if __name__ == "__main__":
    source = physical_source()
    conditional_check(source)
    compression_check(source)
