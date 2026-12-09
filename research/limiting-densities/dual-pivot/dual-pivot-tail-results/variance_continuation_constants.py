"""Arb arithmetic for the conditional variance-continuation lemma.

This does not verify the lemma's finite transform premises.
Requires python-flint==0.9.0.
"""
from flint import arb, ctx
if not __debug__:
    raise SystemExit("Assertions must be enabled")

ctx.prec = 160
h = arb(29) / 20
delta = arb(320) / 237
eta = arb(1) / 8
s = arb(512)
log_ratio = (arb(13) / 6).log()
for label, upper in [
    ("coordinate-1 corner", arb(8)/25 - h*log_ratio),
    ("coordinate-2 endpoint", arb(4)/5 - h*log_ratio),
    ("coordinate-2 corner", arb(19)/25 - h*log_ratio),
    ("coordinate-3 endpoint", arb(19)/25 - h*arb(2).log()),
]:
    assert upper < 0, label
    print(label, upper)

p_bad = (-s*(h-1)*(arb(6)/25-eta)**2).exp()
constant = 24*h*h*delta*delta/(h-1)
gain = (1-p_bad)*(3*h*delta-constant/s)-2
assert 3*h*delta-constant/s > 0
assert gain > 2
print("bad-event bound", p_bad)
print("Schur error constant", constant)
print("buffer coefficient at 512", gain)
print("PASS: arithmetic for the conditional continuation lemma")
