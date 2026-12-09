from flint import arb as A,ctx
import pickle,time
ctx.prec=100
beta=A(12)/7
varC=A(97)/49-A(48)*A.pi()**2/245
b=A('0.09');q=A(1)/4
assert (A('0.4')*b) > (q.exp()/2)*(varC.sqrt()+2*b*q*(A(3)/70).sqrt())**2

def phi(d):
    if abs(d)<A('1e-10'):
        # |exp(d)-1|<2|d|, so all three integrals differ from
        # their values at d=0 by at most 2|d|.
        err=A(0,2*abs(d))
        return [A(1)/j+err for j in [1,2,3]]
    e=d.exp()
    return [d.expm1()/d,((d-1)*e+1)/d**2,((d*d-2*d+2)*e-2)/d**3]

def integrate(x,y,j,i):
    h=A(1)/i;a=A(j)/i
    f0,f1,f2=phi(y-x)
    return 6*h*x.exp()*(a*(1-a)*f0+h*(1-2*a)*f1-h*h*f2)

def L(t):return t*t.log() if t else A(0)

def bounds(nd=64,last=10):
    h=A(1)/nd
    vals=[b*(i*h)**2 for i in range(nd//4+1)]
    for i in range(len(vals),nd*last+1):
        t=i*h
        c=[vals[j]+vals[i-j]+t+beta*(L(j*h)+L((i-j)*h)-L(t)) for j in range(1,i)]
        c=[x-vals[-1] for x in c]
        interior=sum((integrate(x,y,j,i) for j,(x,y) in enumerate(zip(c,c[1:]),1)),A(0))
        def good(d):
            return interior*(-d).exp()+2*integrate(t,c[0]-d,0,i)<1
        lo=0.;hi=1.
        while not good(A(hi)):hi*=2
        for _ in range(30):
            mid=(hi+lo)/2
            if good(A(mid)):hi=mid
            else:lo=mid
        assert good(A(hi))
        vals.append(vals[-1]+A(hi))
        if i%nd==0:print('positive K bound',i/nd,vals[-1],flush=True)
    return vals

if __name__=='__main__':
    start=time.time();vals=bounds()
    pickle.dump([(x.mid().man_exp(),x.rad().man_exp()) for x in vals],open('positive_bounds.pickle','wb'))
    print('elapsed',time.time()-start)
