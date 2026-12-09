"""Arb certificate for the dual-pivot left-tail variational constant.

Requires python-flint==0.9.0. Run with an environment providing that package.
This certifies the variational bound; it does not certify log-concavity.
"""
from flint import arb,ctx
if not __debug__:
 raise SystemExit("Assertions must be enabled")
ctx.prec=160
p=[arb(42884607)/100000000,arb(26877312)/100000000,arb(30238081)/100000000]
q=1+(p[0]+p[1])*(p[1]+2*p[2])
ent=sum(x*x.log() for x in p)
# Ambient gradient of q+sum d log d.
g=[p[1]+2*p[2]+p[0].log()+1,
   p[0]+2*p[1]+2*p[2]+p[1].log()+1,
   2*(p[0]+p[1])+p[2].log()+1]
C=q+ent-sum(p[i]*g[i] for i in range(3))
print('anchor',p)
upper_ratio=q/(-ent)
print('upper hstar q/H',upper_ratio)
for hs in ['1.493095372252','1.493095372253']:
 h=arb(hs);a=h-1
 low=C-a*sum((-v/a).exp() for v in g).log()
 print('h',hs,'global lower bound min(q-hH)',low,'positive',low>0)
 if hs == '1.493095372252':
  assert low > 0, 'The lower endpoint was not certified.'
assert upper_ratio < arb('1.493095372253'), 'The upper endpoint was not certified.'
print('PASS: 1.493095372252 < h_star < 1.493095372253')
