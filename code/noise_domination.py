"""Exhaust pairwise endpoint domination for sort and Find through n=8.

The fourth policy takes a separate maximum for sort and each Find target.
It permits every pivot between endpoint values, inclusively, and the
continuations are maximized separately. Ranks are local and zero-based.
"""
from functools import lru_cache
from itertools import permutations


@lru_cache(None)
def costs(order):
    n = len(order)
    if not n:
        return (0,), (0,), (0,), (0,)
    first, last = order[0], order[-1]
    middle = order[(n - 1)//2]
    med3 = sorted((first, middle, last))[1]
    candidates = range(min(first, last), max(first, last) + 1)
    policies = ((first,), (last,), (med3,), candidates)
    result = []
    for policy, pivots in enumerate(policies):
        upper = [-1] * (n + 1)  # sort, then all n Find ranks
        for pivot in pivots:
            lo = tuple(v for v in order if v < pivot)
            hi = tuple(v - pivot - 1 for v in order if v > pivot)
            a = costs(lo)[policy]
            b = costs(hi)[policy]
            continuation = (a[0] + b[0],) + a[1:] + (0,) + b[1:]
            for k, v in enumerate(continuation):
                upper[k] = max(upper[k], n - 1 + v)
        result.append(tuple(upper))
    return tuple(result)


if __name__ == "__main__":
    for n in range(1, 9):
        orders = 0
        for order in permutations(range(n)):
            first, last, med3, worst = costs(order)
            assert first == costs(order[::-1])[1]
            assert all(m <= w <= a + b for a, b, m, w in zip(first, last, med3, worst))
            assert max(worst[1:]) <= max(first[1:]) + max(last[1:])
            orders += 1
        print(f"n={n}: {orders} sorting orders and {n * orders} selection targets passed")
