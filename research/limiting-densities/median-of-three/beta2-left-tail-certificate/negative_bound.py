from flint import arb as A,ctx
ctx.prec=80
beta=A(12)/7
c=A(3)/10
varC=A(97)/49-A(48)*A.pi()**2/245
assert varC<A('0.05')
def H(u):
    if not u: return A(0)
    return -u*u.log()-(1-u)*(1-u).log()
def B(s): return c*s*(1+s).log()
def test(lo,hi,n=1024):
    s=lo.union(hi)
    ans=A(0)
    # W(s,u) increases on 0<=u<=1/2, since B''(r)<=2c/r.
    for j in range(n):
        u=A(j+1)/(2*n)
        v=1-u
        l=A(j)/(2*n)
        wt=2*(u*u*(3-2*u)-l*l*(3-2*l))
        w=s*(beta*H(u)-1)+B(s*u)+B(s*v)-B(s)
        ans+=wt*w.exp()
    return ans
small=2*c/(1+A(1)/8)**2*A(1)/5
loss=(A(1)/8*(beta*A(2).log()-1)).exp()/2*(A('0.1')+2*c*c/A(64))
assert small>loss
assert (beta-c)*A(2).log()-1+c/A(17)<0
worst=A(0)
# Adaptive s intervals use interval arithmetic throughout.
cells=0
stack=[(A(1)/8,A(16),0)]
while stack:
    l,r,depth=stack.pop()
    z=test(l,r)
    if z<1:
        worst=worst.max(z)
        cells+=1
    else:
        assert depth<20,(l,r,z)
        m=(l+r)/2
        stack.extend([(m,r,depth+1),(l,m,depth+1)])
    if cells and cells%500==0:
        print('cells',cells,'last',l.str(8),r.str(8),'worst',worst.str(8),flush=True)
print('PASS: log E exp(-s X) <= .3 s log(1+s) for all s>=0.',cells,worst,flush=True)
