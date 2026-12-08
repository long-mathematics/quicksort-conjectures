"""Finite checks of the adaptive coupling and stable first-pivot witnesses.

Python 3.9+, standard library. All comparisons are exact. The checks neither
estimate rare event probabilities nor certify the limiting bounds.
"""
from collections import defaultdict
from itertools import permutations
from math import factorial


def full_tree(order):
    """Priorities ordered from earliest pivot to latest, on contiguous ranks."""
    if not order:
        return None, 0
    pivot = order[0]
    left, a = full_tree(tuple(x for x in order if x < pivot))
    right, b = full_tree(tuple(x for x in order if x > pivot))
    return (pivot, left, right), len(order) - 1 + a + b


def prune(tree, lo, hi, descents, scale, means):
    # An interval [lo, hi) is a sorted subsequence iff there is no internal
    # descent in the inverse permutation. Record only revealed pivots.
    m = hi - lo
    if m < 2 or not (descents >> lo) & ((1 << (m - 1)) - 1):
        return None, 0
    pivot, left, right = tree
    a, da = prune(left, lo, pivot, descents, scale, means)
    b, db = prune(right, pivot + 1, hi, descents, scale, means)
    toll = (m - 1)*scale + means[pivot-lo] + means[hi-pivot-1] - means[m]
    return (pivot, a, b), da + db + toll


def coupling(n):
    scale = factorial(n)
    # Compute scaled ordinary means by recurrence, not from harmonic numbers.
    means = [0]
    for m in range(1, n + 1):
        assert 2*sum(means) % m == 0
        means.append((m - 1)*scale + 2*sum(means)//m)
    trees = [full_tree(order) for order in permutations(range(n))]
    groups = 0
    for mask in range(1 << (n - 1)):
        errors = defaultdict(int)
        for tree, total in trees:
            visible, toll = prune(tree, 0, n, mask, scale, means)
            errors[visible] += scale*total - means[n] - toll
        assert all(error == 0 for error in errors.values())
        groups += len(errors)
    return groups


def first_pivot(order):
    """Independently simulate stable Quicksort and selection by true rank."""
    if not order:
        return set()
    pivot = order[0]
    return ({(pivot, x) for x in order[1:]}
            | first_pivot(tuple(x for x in order if x < pivot))
            | first_pivot(tuple(x for x in order if x > pivot)))


def select(order, target):
    steps = {}
    while order:
        pivot = order[0]
        steps[pivot] = set(order[1:])
        if pivot == target:
            return steps
        if target < pivot:
            order = tuple(x for x in order if x < pivot)
        else:
            order = tuple(x for x in order if x > pivot)
    raise AssertionError("missed target")


def witnesses(n):
    target = n//2
    pairs = protected = 0
    for order in permutations(range(n)):
        comparisons = first_pivot(order)
        steps = select(order, target)
        for i, a in enumerate(order):
            for b in order[i+1:]:
                if a < b and all(x < a or x > b for x in order[:i]):
                    assert (a, b) in comparisons
                    pairs += 1
            # Rank cut q is the greatest lower-band rank, with median in it.
            # Earlier pivots have to be either below a or in the upper band.
            if a >= target:
                continue
            for q in range(target, n):
                if all(x < a or x > q for x in order[:i]):
                    assert a in steps and set(range(a + 1, q + 1)) <= steps[a]
                    protected += 1
    return pairs, protected


if __name__ == "__main__":
    print("Pruned conditional-mean identities through n=7:", sum(coupling(n) for n in range(1, 8)))
    checks = [witnesses(n) for n in (1, 3, 5, 7)]
    print("First-pivot comparison witnesses:", sum(p for p, _ in checks))
    print("Protected median-path witnesses:", sum(m for _, m in checks))
