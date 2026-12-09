"""Certified scalar contour iteration for Beta(2,2) high frequencies.

Inputs: certified base envelope h(y)=(1+y^2/160)^-5 on 0<=t<=13,
and the certified positive transform disk produced by the accompanying
Beta2 moment/disk programs. This script certifies the remaining scalar
real-transform bounds; finite complex rectangles are checked separately.
"""
from pathlib import Path
import sys
import time
from flint import arb as A, ctx

if not __debug__:
    raise SystemExit("Assertions must be enabled")
BASE = Path(__file__).resolve().parent
LEFT = BASE.parent / "beta2_work"
sys.path.insert(0, str(LEFT))
from disk import Disk, load_coeff

ctx.prec = 160
BETA = A(12)/7
ALPHA = BETA*A(2).log()-1
assert ALPHA > 0
DISK = Disk(load_coeff(BASE/"positive_disk2500.pickle"),
            R=14, L=512, d=".25", logM=560)


def tail_factor(t):
    t = A(t)
    return ((-ALPHA*t).exp()*DISK.value(t/2).real**2
            /DISK.value(t).real)


def envelope(t):
    return A(".0005")*(7-A(t)).exp()


def uppermax(a, b):
    return a.upper() if a > b else b.upper() if b > a else a.union(b).upper()


def f_grid(scale, upto=8):
    values = [A(0)]
    for j in range(1, upto*scale+1):
        v = A(j)/scale
        values.append(((1+BETA*v)*v.log()).exp()*DISK.value(v).real)
    assert all(v > 0 for v in values[1:])
    return values


def finite_continuation():
    """Continue the global D seed [7,8] to [8,13], at y>=3.5."""
    scale, blockscale = 512, 32
    per = scale//blockscale
    f = f_grid(scale, upto=13)
    expminus = [(A(j)/scale).exp()-1 for j in range(13*scale//2+1)]
    worst = A(0)
    worst_block = None
    for i in range(8*blockscale, 13*blockscale):
        t0, t1 = A(i)/blockscale, A(i+1)/blockscale
        prefactor = 12*t1.exp()/(t1*t1)/f[i*per]/scale
        endpoint = (i+1)*per//2
        cutoff = (i-7*blockscale)*per
        moment, bad = A(0), A(0)
        for k in range(endpoint):
            weight = prefactor*f[k+1]*f[i*per-k]
            moment += weight*expminus[k+1]
            if k >= cutoff:
                bad += weight
        e = envelope(t1)
        ratio = (t1*t1/(t1*t1+A("3.5")**2)
                 *(1+moment+bad/e)+A("4.5")*tail_factor(t0)/e)
        assert ratio < 1, (i, ratio, moment, bad/e)
        if ratio > worst:
            worst, worst_block = ratio.upper(), i
    print("PASS: global D continuation on [8,13], y>=3.5", flush=True)
    print("worst continuation ratio", worst, "block", worst_block, flush=True)


def infinite_continuation_constants():
    """Constants for the analytic t>=13, y>=7/4 continuation.

    The smaller-child real estimates are proved in the companion
    beta2_right_tail_wronskian.md. This checks their algebraic closure.
    """
    t = A(13)
    lam = A(12).sqrt()*(t/2).exp()/t
    y = A(7)/4
    gap_times_t2 = (y*y-A("2.6")*t*t/lam)/(1+y*y/(t*t))
    assert gap_times_t2 > A(".55")
    assert lam > t
    assert 400*(-A(7)).exp() < A(".365")
    remainder = A(".365")*lam**9*(-A(".74")*lam).exp()
    assert lam > 9/A(".74")
    assert remainder < A(".55")
    print("PASS: infinite high-frequency continuation constants", flush=True)
    print("gap times t^2 at 13", gap_times_t2, flush=True)
    print("lambda^2-scaled remainder bound", remainder, flush=True)


def main():
    start = time.time()
    for t, bound in [(3,".35"),(4,".147"),(5,".03"),
                     (6,".0013"),(7,".0000035")]:
        value = tail_factor(t)
        assert value < A(bound)
        print("PASS tail-factor input", t, value, flush=True)

    # Positive real upper sums for the smaller-child posterior.
    # Parent blocks have width 1/32, integration cells width 1/512.
    scale = 512
    blockscale = 32
    cells_per_block = scale//blockscale
    f = f_grid(scale)
    nblocks = 8*blockscale
    rows = [None]*nblocks
    forcing = [None]*nblocks
    horizontal = [None]*nblocks
    for i in range(3*blockscale, nblocks):
        t0 = A(i)/blockscale
        t1 = A(i+1)/blockscale
        prefactor = 12*t1.exp()/(t1*t1)/f[i*cells_per_block]/scale
        endpoint = (i+1)*cells_per_block//2
        row = [A(0)]*((endpoint+cells_per_block-1)//cells_per_block)
        for k in range(endpoint):
            j = k//cells_per_block
            row[j] += prefactor*f[k+1]*f[i*cells_per_block-k]
        rows[i] = row
        forcing[i] = (A("4.5")*tail_factor(t0)).upper()
        horizontal[i] = (t1*t1/(t1*t1+625)).upper()

    # A bounded number of true majorant iterations, with no convergence
    # assumption: the exact contour identity preserves each implication.
    values = [A(1)]*nblocks
    passed = False
    for iteration in range(1,9):
        new = [A(1)]*nblocks
        for i in range(3*blockscale,nblocks):
            integral = sum(weight*uppermax(values[i-j],values[i-j-1])
                           for j,weight in enumerate(rows[i]))
            candidate = horizontal[i]*integral+forcing[i]
            if candidate < 1:
                new[i] = candidate.upper()
        values = new
        ratios = [values[i]/envelope(A(i+1)/blockscale)
                  for i in range(7*blockscale,nblocks)]
        worst = ratios[0]
        for ratio in ratios[1:]:
            worst = uppermax(worst,ratio)
        print("iteration",iteration,"worst B/D on [7,8]",worst,flush=True)
        if all(ratio < 1 for ratio in ratios):
            print("PASS: global high envelope on 7<=t<=8, y>=25",flush=True)
            print("iterations needed",iteration,flush=True)
            passed = True
            break
    assert passed, "Eight scalar contour iterations did not close the seed."
    finite_continuation()
    infinite_continuation_constants()
    print("elapsed",time.time()-start,flush=True)


if __name__ == "__main__":
    main()
