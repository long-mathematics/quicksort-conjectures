"""Finite adversarial checks of the two global pivot models. Python 3.9+.

Exhaustive checks of schedule mechanics do not establish asymptotic bounds.
All checks run without third-party dependencies.
"""
from itertools import combinations, permutations, product
from math import gcd, isqrt


def audit_schedule(draws, cleanup):
    """Run actual interval splits. Compare independently to first-hit times."""
    n = len(draws)
    clock = draws + cleanup
    intervals = [list(range(n))]
    hit = {}
    compared = {}
    last = {}
    for t, pivot in enumerate(clock):
        live = next((part for part in intervals if pivot in part), None)
        if live is None:
            assert pivot in hit
            continue
        hit[pivot] = t
        intervals.remove(live)
        pos = live.index(pivot)
        intervals.extend(part for part in (live[:pos], live[pos + 1:]) if part)
        for target in live:
            if target == pivot:
                continue
            pair = min(target, pivot), max(target, pivot)
            assert pair not in compared
            compared[pair] = (pivot, t)
            direction = 1 if pivot > target else -1
            d = abs(target - pivot)
            key = (target, direction)
            assert d < last.get(key, n)
            last[key] = d
            m = 1 << (d.bit_length() - 1)
            # The entire intervening block must be missing before the pivot.
            # This includes all n initial draws when the pivot is in cleanup.
            assert all(target + direction * r not in clock[:t] for r in range(1, m))
    assert not intervals and len(hit) == n
    expected = {}
    for i, j in combinations(range(n), 2):
        first = min(range(i, j + 1), key=hit.__getitem__)
        if first in (i, j):
            expected[i, j] = (first, hit[first])
    assert compared == expected


def audit_affine(p):
    """Exact integer version of the Farey boxes for the inverse permutation."""
    checked = 0
    for m in range(2, isqrt(p) // 4 + 1):
        used = set()
        for q in range(2, m + 1):
            for a in range(1, q):
                if gcd(a, q) != 1:
                    continue
                slopes = [u for u in range(1, p) if 0 <= 2*m*(u*q - a*p) < p]
                starts = range((p + 2*q - 1) // (2*q))
                assert 4*q*m*len(slopes) >= p and 4*q*len(starts) >= p
                assert used.isdisjoint(slopes)
                used.update(slopes)
                for slope, start in product(slopes, starts):
                    assert 2*start < p
                    assert all((start + j*slope) % p > start for j in range(1, m+1))
                    checked += 1
    return checked


if __name__ == "__main__":
    count = 0
    for n in range(1, 6):
        for draws in product(range(n), repeat=n):
            for cleanup in permutations(sorted(set(range(n)).difference(draws))):
                audit_schedule(draws, cleanup)
                count += 1
    print(f"{count} schedules including all cleanup orders through n=5 passed")
    p = 11
    # Every triple of distinct positions receives all ordered triples exactly
    # once. Noninjective and constant polynomials test many repeated draws.
    family = [tuple((a*t*t + b*t + c) % p for t in range(p))
              for a, b, c in product(range(p), repeat=3)]
    for i, j, k in combinations(range(p), 3):
        assert len({(d[i], d[j], d[k]) for d in family}) == p**3
    for d in family:
        missing = sorted(set(range(p)).difference(d))
        audit_schedule(d, tuple(missing))
        audit_schedule(d, tuple(reversed(missing)))
    print(f"{p**3} three-wise schedules with two extreme cleanup orders passed")
    print(f"{audit_affine(1031)} affine slope/start witnesses for p=1031 passed")
