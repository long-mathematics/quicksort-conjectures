import pickle,sys,time
from flint import arb as A,acb as C,arb_poly as P,acb_poly as CP,arb_series as S,ctx
from math import factorial

def load_coeff(path):
    return [A(tuple(map(int,mid)),tuple(map(int,rad))) for mid,rad in pickle.load(open(path,'rb'))]

def build(path,save=None,prec=6000,R=4,L=240,d='1.5'):
    ctx.prec=prec
    mm=load_coeff(path)
    n=len(mm)-1
    ctx.cap=n+1
    d=A(d);R=A(R);L=A(L)
    scale=2*R*L/(R+L);p=(L-R)/(L+R)
    c=list(S(mm)*(S([0,d]).exp()))
    u=[A(0)];v=[A(1)]
    ap=A(1);f=A(1)
    for j in range(1,n+1):
        ap*=scale
        if j>1:f*=j-1
        u.append(c[j]*ap/f)
        v.append(v[-1]*(-p)/j)
    prod=P(u)*P(v)
    out=[A(1)]+[prod[j]*factorial(j-1) for j in range(1,n+1)]
    print('disk bits',min(z.rel_accuracy_bits() for z in out if z!=0),flush=True)
    if save:pickle.dump([(z.mid().man_exp(),z.rad().man_exp()) for z in out],open(save,'wb'))
    return out

class Disk:
    def __init__(self,coeff,R=4,L=240,d='1.5',logM=38):
        self.n=len(coeff)-1
        R=A(R);L=A(L)
        self.p=(L-R)/(L+R)
        self.a=2*R*L/(L+R)
        # Arb's real-polynomial/complex-argument evaluator uses stable
        # rectangular splitting. Acb's generic Horner evaluator can suffer
        # catastrophic interval wrapping near the unit circle.
        self.poly=P([x+0 for x in coeff])
        self.p1=self.poly.derivative()
        self.p2=self.p1.derivative()
        self.d=A(d)
        self.M=A(logM).exp()
    def value(self,z):
        z=C(z);q=z/(self.a-self.p*z);r=abs(q)
        assert r<1
        error=self.M*r**(self.n+1)/(1-r)
        v=self.poly(q)+C(A(0,error),A(0,error))
        return v*(-self.d*z).exp()
    def raw(self,z,order=2):
        z=C(z);q=z/(self.a-self.p*z);r=abs(q)
        assert r<1
        # e^38 coefficients bound; derivative tails in w.
        old=ctx.cap;ctx.cap=order+1
        tail=(S([r,1])**(self.n+1))/(1-S([r,1]))*self.M
        errs=[tail[k]*factorial(k) for k in range(order+1)]
        ctx.cap=old
        vals=[self.poly(q),self.p1(q),self.p2(q)][:order+1]
        vals=[v+C(A(0,e),A(0,e)) for v,e in zip(vals,errs)]
        return vals
    def jet(self,z):
        z=C(z);v,d1,d2=self.raw(z)
        wp=self.a/(self.a-self.p*z)**2
        wpp=2*self.a*self.p/(self.a-self.p*z)**3
        k1=d1/v*wp-self.d
        k2=(d2/v-(d1/v)**2)*wp**2+(d1/v)*wpp
        return v*(-self.d*z).exp(),k1,k2

if __name__=='__main__':
    start=time.time()
    path=sys.argv[1] if len(sys.argv)>1 else 'moments1000.pickle'
    cf=build(path,path.replace('moments','disk'))
    ctx.prec=200
    disk=Disk(cf)
    for s in [0,1,2,4,8,16,32,64,128]:
        val,k1,k2=disk.jet(-s)
        print(s,'logM',val.real.log(),'mean',k1.real,'svar',s*k2.real,flush=True)
    print('elapsed',time.time()-start)
