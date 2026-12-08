"""Small exhaustive checks for notes/adaptive.md. Only the control flow is in-place.

Python lists emulate a stable partition. The constant-space theorem instead uses
the cited word-RAM stable partition primitive.
"""
from collections import Counter
from itertools import permutations
from math import factorial, prod


def signature(q):
    runs = [1]
    for a, b in zip(q, q[1:]):
        if a < b:
            runs[-1] += 1
        else:
            runs.append(1)
    return tuple(runs)


def count_bounds(runs):
    lengths = []
    singletons = 0
    multiplicity = 1
    for size in runs:
        if size == 1:
            singletons += 1
        else:
            if singletons:
                lengths.append(singletons)
            multiplicity *= (singletons+2)**2
            lengths.append(size)
            singletons = 0
    if singletons:
        lengths.append(singletons)
    multiplicity *= (singletons+2)**2
    return factorial(sum(runs))//prod(map(factorial, lengths)), multiplicity


def split(a, pivot):
    return [x for x in a if x < pivot], [x for x in a if x > pivot]


def recursive(a, choose, trace):
    if a == sorted(a):
        return
    trace.append(tuple(a))
    left, right = split(a, choose(a))
    recursive(left, choose, trace)
    recursive(right, choose, trace)


def stoppers(perm, choose):
    n = len(perm)
    a = list(perm) + [n, n]
    lo, hi = 0, n-1
    trace = []
    while True:
        sub = a[lo:hi+1]
        assert all(x < a[hi+1] <= a[hi+2] for x in sub)
        if sub != sorted(sub):
            trace.append(tuple(sub))
            pivot = choose(sub)
            left, right = split(sub, pivot)
            a[lo:hi+1] = left + [pivot] + right
            i = lo+len(left)
            a[i+1], a[hi+1] = a[hi+1], a[i+1]
            hi = i-1
        elif hi == n-1:
            assert a == list(range(n)) + [n, n]
            return trace
        else:
            lo = hi+2
            v = lo+1
            while a[v] < a[lo]:
                v += 1
            a[lo], a[v-1] = a[v-1], a[lo]
            hi = v-2


if __name__ == '__main__':
    for n in range(1, 9):
        counts = Counter()
        for perm in permutations(range(n)):
            counts[signature(perm)] += 1
            for choose in (min, max, lambda a: a[0], lambda a: a[len(a)//2]):
                trace = []
                recursive(list(perm), choose, trace)
                assert stoppers(perm, choose) == trace
        assert len(counts) == 2**(n-1)
        for runs, actual in counts.items():
            arrangements, multiplicity = count_bounds(runs)
            assert actual <= arrangements <= multiplicity * actual
        print(f'n={n}: {factorial(n)} permutations, {len(counts)} ordered types, four pivot policies passed')
