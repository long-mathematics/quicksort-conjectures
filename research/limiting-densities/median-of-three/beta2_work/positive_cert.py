from positive_common import *
from multiprocessing import Pool
beta=A(12)/7
def lam(t):return A(12).sqrt()*(t/2).exp()/t
def dp(z):return 3/z+beta*(z.log()+1)-1
def dpp(z):return -3/z**2+beta/z
def H(q2):return (-A('.16')*q2.min(A(36))).exp()*(36/q2.max(A(36)))**3

def checkrow(j,ymax_override=None):
    t,h,r,m,T,e,E=interpolate(j);B=A(0,e);ee=C(B,B)
    ps=[[p,p.derivative(),p.derivative().derivative(),p.derivative().derivative().derivative()] for p in T]
    de=[C(A(0,E*factorial(k)/A('.18')**k),A(0,E*factorial(k)/A('.18')**k)) for k in range(4)]
    def deriv(i,z,k=2):
        v=[ps[i][l](z)+de[l] for l in range(k+1)];a=v[1]/v[0]
        if k==1:return a/h
        b=v[2]/v[0]-a*a
        if k==2:return b/h**2
        return (v[3]/v[0]-3*a*b-a**3)/h**3
    def real(a,b,n=0):
        d=A((a+b)/2,(b-a)/2);s=t+h*d
        mu=A(m)+deriv(0,C(d),1).real;V=deriv(0,C(d)).real
        ok=True
        if t>=1:ok=mu+dp(s)<A('1.05')*lam(s) and V<A('.6')*lam(s)
        if ok:return
        assert n<20,('real',j,s,mu,V)
        mid=(a+b)/2;real(a,mid,n+1);real(mid,b,n+1)
    real(-.5,.5)
    if t<1:
        def small(a,b,n=0):
            d=((a+b)/2).union((a+b)/2) if a==b else a.union(b)
            s=t+h*d
            M=r*(A(m)*(h*d)).exp()*(T[0](d).real+B)
            mu=A(m)+deriv(0,C(d),1).real;V=deriv(0,C(d)).real
            F=(s.log()*(1+beta*s)).exp()*M
            J=1/s+beta*(s.log()+1)+mu
            Fp=F*J;Fpp=F*(J*J-1/s**2+beta/s+V)
            if Fp<4 and abs(Fpp)<12:return
            assert n<20,('small-child',j,s,Fp,Fpp)
            mid=(a+b)/2;small(a,mid,n+1);small(mid,b,n+1)
        low=max(A('-.5'),(A('.1')-t)/h)
        if low<A('.5'):small(low,A('.5'))
    def run(i,a,b,l,u,n):
        d=A((a+b)/2,(b-a)/2);s=t+h*d
        z=C(d,A((l+u)/2,(u-l)/2));y=(i+z.imag)*h
        high=(t>=6 and (i+u)*h>=3.5) or (t>=12 and (i+u)*h>=1.75)
        boot=t>=12 and (i+l)*h<=1.7501
        if i==0:
            V=deriv(0,z);ok=V.real>A(1)/16
            if boot:ok=ok and V.real>A('.32')*lam(s) and abs(V)<A('.59')*lam(s)
            if ok:return
        else:
            p=(T[i](z)+ee)/(T[0](d).real+B);L=abs(p)
            ok=L*(1+y*y/160)**5<1
            if high:ok=ok and L*(1+y*y/160)**5<A('.0005')*(7-s).exp()
            if boot:
                LAM=lam(s);HH=H(LAM*y*y)
                D=(ps[i][1](z)+de[1])/h/(T[0](d).real+B)-deriv(0,C(d),1).real*p
                ok=ok and L<HH and abs(D)<A('.6')*LAM*y*HH
            if ok:return
        assert n<28,('CF',j,i,s,y,high,boot,L if i else V)
        if b-a>u-l:
            c=(a+b)/2;run(i,a,c,l,u,n+1);run(i,c,b,l,u,n+1)
        else:
            c=(l+u)/2;run(i,a,b,l,c,n+1);run(i,a,b,c,u,n+1)
    ymax=Y(t+h/2) if ymax_override is None else ymax_override
    for i in range(len(T)):
        if (i-.5)*h>=ymax:break
        run(i,-.5,.5,0 if i==0 else -.5,min(.5,ymax/h-i),0)

    if t+h/2==13:
        d=A('.5');s=A(13);LAM=lam(s)
        lreal=A(m)+deriv(0,C(d),1).real+dp(s)
        def residual(i,lo,hi,n=0):
            yy=A((lo+hi)/2,(hi-lo)/2);y=(i+yy)*h;z=C(d,yy);zz=C(s,y)
            sig=C(0,y/2).exp()*s/zz
            if i==0:
                rem=deriv(0,z)-lreal*sig*(A('.5')-1/zz)+dpp(zz)
                ok=abs(rem)<A('.04')*LAM
            else:
                p=(T[i](z)+ee)/(T[0](d).real+B)
                D=(ps[i][1](z)+de[1])/h/(T[0](d).real+B)-deriv(0,C(d),1).real*p
                rem=D-lreal*(sig-1)*p+(dp(zz)-dp(s))*p
                ok=abs(rem)<A('.04')*LAM*y*H(LAM*y*y)
            if ok:return
            assert n<28,('residual',i,y,rem)
            mid=(lo+hi)/2;residual(i,lo,mid,n+1);residual(i,mid,hi,n+1)
        for i in range(len(T)):
            if (i-.5)*h>=1.75:break
            residual(i,0 if i==0 else -.5,min(.5,1.75/h-i))
    return j,'ok'

def safecheck(j):
    try:return checkrow(j)
    except Exception as exc:return j,str(exc)

if __name__=='__main__':
    start=time.time()
    with Pool(8) as pool:
        for j,result in pool.imap_unordered(safecheck,range(len(ROWS))):
            print(j,result,flush=True)
            assert result=='ok'
    print('PASS all positive base, high-frequency, real, and right-bootstrap finite seeds;',len(ROWS),'rows; elapsed',time.time()-start)

