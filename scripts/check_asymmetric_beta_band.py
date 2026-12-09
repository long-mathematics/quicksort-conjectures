"""Prove failure throughout a finite and unbounded region of asymmetric beta parameters."""

from argparse import ArgumentParser
from multiprocessing import get_context

from check_beta_range import ORDER, TERMS, shifted_moments
from flint import arb as A
from flint import ctx


def test(w, h):
    # The beta integration-by-parts recurrence gives the raw moments of
    # sqrt(a+b)*(2U-1). Even powers suffice after interchanging the two children.
    moments = [A(1), h]
    for k in range(1, 2 * (TERMS + ORDER)):
        moments.append((h * moments[-1] + k * moments[-2]) / (1 + k * w))
    m = shifted_moments(w, even_moments=moments[::2])
    return (
        m is not None
        and m[5] > 0
        and m[6] > 0
        and m[7] > 0
        and m[5] * m[7] > (1 + A(1) / 10000) * m[6] ** 2
    )


def strip(i):
    ctx.prec = 120
    w = (A(i) / 262144).union(A(i + 1) / 262144)
    stack = [(A(0), A(1) / 2)]
    count = 0
    while stack:
        lo, hi = stack.pop()
        if test(w, lo.union(hi)):
            count += 1
        else:
            assert hi - lo > A("1e-7"), (w, lo, hi)
            mid = (lo + hi) / 2
            stack.extend(((lo, mid), (mid, hi)))
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=4)
    with get_context("spawn").Pool(p.parse_args().jobs) as pool:
        count = sum(pool.map(strip, range(64)))
    print("Closed boxes covering N >= 4096 and |a-b| <= sqrt(N)/2:", count)
    print("Shifted moments of orders 5, 6 and 7 positive; m5*m7 > 1.0001*m6^2.")
