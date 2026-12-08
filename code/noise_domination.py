"""Exhaust pairwise endpoint domination for sort and Find through n=8.

The fourth policy takes a separate maximum for sort and each Find target.
The fifth entry minimizes over those same pivots. Both allow all
continuations and optimize each target separately. Ranks are local and zero-based.
"""
from functools import lru_cache
from itertools import permutations


@lru_cache(None)
def costs(order):
    n = len(order)
    if not n:
        return ((0,),) * 5
    first, last = order[0], order[-1]
    middle = order[(n - 1)//2]
    med3 = sorted((first, middle, last))[1]
    candidates = range(min(first, last), max(first, last) + 1)
    policies = ((first,), (last,), (med3,), candidates, candidates)
    result = []
    for policy, pivots in enumerate(policies):
        choose = min if policy == 4 else max
        optimum = [n*n if policy == 4 else -1] * (n + 1)  # sort, then all n Find ranks
        for pivot in pivots:
            lo = tuple(v for v in order if v < pivot)
            hi = tuple(v - pivot - 1 for v in order if v > pivot)
            a = costs(lo)[policy]
            b = costs(hi)[policy]
            continuation = (a[0] + b[0],) + a[1:] + (0,) + b[1:]
            for k, v in enumerate(continuation):
                optimum[k] = choose(optimum[k], n - 1 + v)
        result.append(tuple(optimum))
    return tuple(result)


def greedy_charge(order, target, *, switch=False):
    """Only count steps forced by endpoints on the same side of target.

    Stop as soon as even one endpoint reaches or crosses the target.
    The greedy pivot chosen here eliminates as many records as possible.
    """
    lower, upper = 0, len(order)
    charge = 0
    high = order[0] > target
    while True:
        left = next(x for x in order if lower <= x < upper)
        right = next(x for x in reversed(order) if lower <= x < upper)
        if (high or switch) and min(left, right) > target:
            charge += upper - lower - 1
            upper = min(left, right)
        elif (not high or switch) and max(left, right) < target:
            charge += upper - lower - 1
            lower = max(left, right) + 1
        else:
            return charge


def pair_charge(order, t):
    """Section 9 of notes/noise-find.md, with arms read from the outside in."""
    left, right = order[:t], order[:-t-1:-1]
    ceiling = max(max(left), max(right))
    anchors = sum(x > ceiling for x in order[t:-t])
    # After each pair the cutoff dominates both prefixes up to the marks.
    # Stop when either arm has no eligible key left.
    cutoff, pairs = -1, 0
    for _ in range(t):
        a = next((x for x in left if x > cutoff), None)
        b = next((x for x in right if x > cutoff), None)
        if a is None or b is None:
            break
        cutoff = max(a, b)
        pairs += 1
    return anchors, pairs


if __name__ == "__main__":
    cases = positive = multiple = 0
    for n in range(1, 9):
        orders = 0
        for order in permutations(range(n)):
            first, last, med3, worst, best = costs(order)
            assert first == costs(order[::-1])[1]
            assert all(m <= w <= a + b for a, b, m, w in zip(first, last, med3, worst))
            assert max(worst[1:]) <= max(first[1:]) + max(last[1:])
            for target in range(n):
                assert greedy_charge(order, target) <= best[target + 1]
            for t in range(1, (n + 1)//2):
                anchors, pairs = pair_charge(order, t)
                assert anchors * pairs <= best[n]  # index n selects local rank n-1
                cases += 1
                positive += anchors * pairs > 0
                multiple += anchors > 0 and pairs >= 2
            orders += 1
        print(f"n={n}: {orders} sorting orders and {n * orders} selection targets passed (upper and greedy lower bounds)")
    assert multiple > 0
    print(f"Maximum selection: {cases} arm splits, {positive} positive charges, "
          f"{multiple} with at least two pairs and an anchor.")
    # An attempted extension that lets the two endpoints switch sides fails.
    order = (0, 5, 2, 4, 3, 6, 1)
    assert greedy_charge(order, 4, switch=True) == 12
    assert costs(order)[4][5] == 11
    print("Switching sides fails at n=7: greedy charge 12, optimal cost 11.")
