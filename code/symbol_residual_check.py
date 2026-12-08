"""Exact finite checks of the frozen-tree and nested-record identities.

Use distinct locations on a grid in [0,64). Enumerate arrival orders, with
neither Monte Carlo sampling nor the limiting variance formula as an oracle.
"""
from bisect import bisect
from collections import Counter
from functools import lru_cache
from itertools import permutations
from math import factorial
from fractions import Fraction as Q


KEYS = (3, 5, 11, 23, 29, 43, 59)
QUERIES = (7, 13, 30, 41)
LEVELS = range(4)


def label(x, k):
    return x >> (6-k)


def in_bin(keys, x, k):
    return tuple(y for y in keys if label(y, k) == label(x, k))


@lru_cache(None)
def cost(keys):
    """Literal first-pivot recursion, preserving the order on each side."""
    if len(keys) < 2:
        return 0
    root = keys[0]
    lo = tuple(x for x in keys if x < root)
    hi = tuple(x for x in keys if x > root)
    return len(keys)-1+cost(lo)+cost(hi)


def depth(keys, x):
    return cost(keys+(x,))-cost(keys)


def freeze(keys, r):
    early = keys[:r]
    late = keys[r:]
    gaps = [[] for _ in range(r+1)]
    cuts = sorted(early)
    for x in late:
        gaps[bisect(cuts, x)].append(x)
    assert cost(keys) == (cost(early)+sum(depth(early, x) for x in late)
                          +sum(cost(tuple(g)) for g in gaps))


def prediction(x):
    """Probability generating function of weighted independent records."""
    p = Counter({0: 1})
    denom = 1
    for right in (False, True):
        side = sorted((y for y in KEYS if (y > x) == right), key=lambda y: abs(y-x))
        for j, y in enumerate(side, 1):
            weight = sum(label(y, k) == label(x, k) for k in LEVELS)
            q = Counter()
            for a, b in p.items():
                q[a] += (j-1)*b
                q[a+weight] += b
            p = q
            denom *= j
    n = factorial(len(KEYS))
    return Counter({a: v*(n//denom) for a, v in p.items() if v})


def variance(x):
    """Sum of the max-level covariance terms from (10)."""
    value = Q(0)
    for k in LEVELS:
        keys = in_bin(KEYS, x, k)
        for right in (False, True):
            m = sum((y > x) == right for y in keys)
            value += (2*k+1)*sum(Q(i-1, i*i) for i in range(1, m+1))
    return value


def main():
    hist = {x: Counter() for x in QUERIES}
    left, right, joint = Counter(), Counter(), Counter()
    n = factorial(len(KEYS))
    for keys in permutations(KEYS):
        for r in range(len(keys)+1):
            freeze(keys, r)
        truncated = {}
        for x in QUERIES:
            d = [depth(in_bin(keys, x, k), x) for k in LEVELS]
            hist[x][sum(d)] += 1
            truncated[x] = sum(d[1:])
        a, b = truncated[13], truncated[41]
        left[a] += 1
        right[b] += 1
        joint[a, b] += 1
    print(f'{n} permutations, {n*(len(KEYS)+1)} frozen-tree identities')
    for x, h in hist.items():
        assert h == prediction(x)
        mean = sum(Q(k*v, n) for k, v in h.items())
        var = sum(Q(k*k*v, n) for k, v in h.items())-mean**2
        assert var == variance(x)
        print(f'query {x:2d}/64: full record law matches, variance = {var}')
    assert len(left) > 1 and len(right) > 1
    for a in left:
        for b in right:
            assert n*joint[a, b] == left[a]*right[b]
    print('Queries 13/64 and 41/64 have independent depths after removing level zero.')


if __name__ == '__main__':
    main()
