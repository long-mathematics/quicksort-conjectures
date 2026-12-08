"""Exhaust stable first-k scans on ordered multisets. Python standard library.

Counts partition scans only. Median selection and terminal insertion comparisons
are implementation dependent. Do not run with assertions disabled.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod


@lru_cache(None)
def words(x):
    return factorial(sum(x)) // prod(factorial(a) for a in x)


def ordered_words(n):
    # Delete the last entry and close a rank gap if its value was unique.
    # This inverse makes the two extension operations disjoint and exhaustive.
    if not n:
        yield (), ()
        return
    for seq, x in ordered_words(n-1):
        for i, a in enumerate(x):
            yield seq+(i,), x[:i]+(a+1,)+x[i+1:]
        for i in range(len(x)+1):
            yield tuple(j+(j >= i) for j in seq)+(i,), x[:i]+(1,)+x[i:]


def rank_weights(x, k):
    m, t = sum(x), k//2
    offset = 0
    for a in x:
        yield sum(comb(r-1, t)*comb(m-r, t)
                  for r in range(offset+1, offset+a+1))
        offset += a


@lru_cache(None)
def mean_scan(x, k):
    m = sum(x)
    if m < k:
        return Q(0)
    return m + sum(Q(w, comb(m,k))*(mean_scan(x[:i],k)+mean_scan(x[i+1:],k))
                   for i,w in enumerate(rank_weights(x,k)) if w)


def observe(seq, k, root=None):
    if len(seq) < k:
        return 0
    v = sorted(seq[:k])[k//2]
    left = tuple(i for i in seq if i < v)
    right = tuple(i for i in seq if i > v)
    if root is not None:
        root[(v,left,right)] += 1
    return len(seq)+observe(left,k)+observe(right,k)


def profiles(n):
    if n == 0:
        yield ()
    else:
        for i in range(1,n+1):
            for z in profiles(n-i):
                yield (i,)+z


def check_size(n):
    ks = range(1,n+1,2)
    counts = Counter()
    roots = defaultdict(Counter)
    scans = Counter()
    for seq,x in ordered_words(n):
        counts[x] += 1
        for k in ks:
            scans[x,k] += observe(seq,k,roots[x,k])
    assert set(counts) == set(profiles(n))
    for x,count in counts.items():
        assert count == words(x)
        for k in ks:
            w = list(rank_weights(x,k))
            assert sum(w) == comb(n,k)
            assert Q(scans[x,k],count) == mean_scan(x,k)
            seen = Counter()
            for (i,left,right), c in roots[x,k].items():
                pairs = words(x[:i])*words(x[i+1:])
                # Every possible ordered child pair must have the same multiplicity.
                assert c*pairs*comb(n,k) == count*w[i]
                seen[i] += 1
            assert all(seen[i] == (words(x[:i])*words(x[i+1:]) if v else 0)
                       for i,v in enumerate(w))
    print(f'n={n}: {len(counts)} profiles, {sum(counts.values())} words, {len(ks)} sample sizes')


def iid_check(n):
    for x in profiles(n):
        # Enumerate every possible realized count vector including zeros.
        def outcomes(rem, i=0):
            if i == len(x)-1:
                yield (rem,)
            else:
                for a in range(rem+1):
                    for y in outcomes(rem-a,i+1):
                        yield (a,)+y
        iid = sum(words(y)*prod(a**b for a,b in zip(x,y))*
                  mean_scan(tuple(b for b in y if b),1) for y in outcomes(n))/n**n
        difference = Q(0)
        for i,a in enumerate(x):
            for j in range(i+1,len(x)):
                s = sum(x[i:j+1])
                difference += Q(2*a*x[j],s*s)*(1-Q(n-s,n)**n)
        assert mean_scan(x,1)-iid == difference
        assert (difference > 0) == (len(x)>1)
        assert difference < 2*n


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for n in range(1,8):
        check_size(n)
        iid_check(n)
    print('All stable child-pair laws, exact mean scans and k=1 model differences passed.')
