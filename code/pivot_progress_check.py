"""Finite tests for notes/pivot-progress.md. Run with assertions enabled."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod


def path_projection():
    n, k = 7, 2
    blocks = [(0,), (1, 2), (3, 4), (5, 6)]
    paths = list(product(*blocks))
    tape = list(product(*(range(t + 1, n + 1) for t in range(n))))
    assert len(tape) == factorial(n)
    source = (5, 1, 3, 7, 6, 2, 4)
    full, short = [], []
    for js in tape:
        # Convert the rank tape to uniform-position cells, using midpoint jitters.
        pos = [tuple(x for x in source if x > t).index(j) for t, j in enumerate(js)]
        visits = []

        def sort(items, t, spine):
            if not items:
                return t
            if spine:
                visits.append(t)
            i = len(items) * (2 * pos[t] + 1) // (2 * (n - t))
            p = items[i]
            t = sort([x for x in items if x < p], t + 1, False)
            return sort([x for x in items if x > p], t, spine)

        assert sort(source, 0, True) == n
        expected = [0]
        while js[expected[-1]] < n:
            expected.append(js[expected[-1]])
        assert visits == expected

        z = y = 0
        for path in paths:
            h = [(n - v) * (js[v] == u) - 1 for v, u in zip(path, path[1:])]
            z += prod(1 + a for a in h)
            y += sum(prod(c) for i in range(k + 1) for c in combinations(h, i))
        full.append(F(z, len(paths)))
        short.append(F(y, len(paths)))
        if z:
            assert len(visits) >= len(blocks)
            assert all(a in b for a, b in zip(visits, blocks))

    # Independently project using conditional tables on each subset of the tape.
    def project(values):
        result = [F(0)] * len(tape)
        for size in range(k + 1):
            # Multiplicity of one conditional expectation after inclusion-exclusion.
            coeff = sum((-1)**j * comb(n - size, j) for j in range(k - size + 1))
            for coords in combinations(range(n), size):
                keys = [tuple(js[t] for t in coords) for js in tape]
                table = defaultdict(int)
                for key, val in zip(keys, values):
                    table[key] += val
                count = len(tape) // len(table)
                contrib = {key: val * coeff / count for key, val in table.items()}
                result = [r + contrib[key] for r, key in zip(result, keys)]
        return result

    assert sum(full) == len(tape)
    assert project(full) == short
    # Pick a finite clipping point giving a nonzero residual of norm at most one.
    cap = max(short) - F(1, 256)
    clipped = [min(f, cap) for f in short]
    remainder = project([a - b for a, b in zip(short, clipped)])
    assert 0 < max(map(abs, remainder)) <= 1
    eps = 1 / (2 * (cap + 1))
    corrected = [1 + eps * (p - f - r) for p, f, r in zip(full, clipped, remainder)]
    assert all(d >= eps * p for d, p in zip(corrected, full))
    for i, j in combinations(range(n), 2):
        pairs = defaultdict(int)
        for js, mass in zip(tape, corrected):
            pairs[js[i], js[j]] += mass
        assert len(pairs) == (n - i) * (n - j)
        assert set(pairs.values()) == {F(len(tape), len(pairs))}
    print(f"DFS and projection: {len(tape)} tapes, {len(paths)} paths, all pairs exact.")


def coefficient_checks():
    # Rational half-plane, entropy, imaginary-part and Abel error checks.
    assert prod((15 + 10*j)**2 + 27**2 for j in range(64)) > factorial(65)**2 * 100**64
    assert F(27, 10) * sum(F(2, 2*j+3) for j in range(64)) < 12
    assert sum(F(1, j) for j in range(2, 66)) > F(7, 10) * (F(392, 65) - 1)
    assert sum(F(7, 10)**j / factorial(j) for j in range(5)) > 2  # log 2 < .7
    assert 64 * F(168, 100) > 24 * (F(123, 100)**2 + F(169, 100)**2)
    assert 8**2 * 65 < 65**2 and 4 * 65 < 17**2
    print("Root exclusion, entropy and oscillatory coefficient bounds verified.")

    # Test the generating functions at an arbitrary rational classification slope
    # and with a nonzero sequence of excesses.
    gamma = F(13, 3)
    excess = [F(1, j + 1) for j in range(250)]
    for j in range(201):
        replacement = comb(j, 2)
        if j >= 65:
            replacement += (gamma - 64) * (j - 64) - comb(j - 64, 2)
        replacement += sum(excess[:max(0, j - 64)])
        expected = comb(j, 2) if j < 64 else 2016 + gamma*(j - 64) + sum(excess[:j - 64])
        assert replacement == expected

    def beta(m, z):
        return F(factorial(m-1), prod(z + h for h in range(m)))

    for r in range(4, 73):
        p = prod(r + h for h in range(64)) - factorial(65)
        assert 1 / beta(66, r - 2) == (r - 2) * (r - 1) * (1 + F(p, factorial(65)))
        assert beta(67, r - 3) / beta(66, r - 2) == F(66, r - 3)
        assert beta(3, r - 3) / beta(66, r - 2) == F(2, r - 3) * (1 + F(p, factorial(65)))
        for j in range(10):
            assert beta(66+j, r-1) == beta(66+j, r-2) - beta(67+j, r-2)
    print("Toll identity: 201 coefficients. Beta identities: 69 arguments, 10 offsets.")


if __name__ == "__main__":
    path_projection()
    coefficient_checks()
