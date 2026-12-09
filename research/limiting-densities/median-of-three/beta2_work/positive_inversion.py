"""Finite inversion inequalities, conditional on the stated global tail bound."""
from positive_common import *
from multiprocessing import Pool
def trial(j,part=0,n=1):
    t,h,r,m,T,e,E=interpolate(j)
    if t<7:return j,None,None,None,None,True
    def mean(d):return A(m)+(T[0].derivative()(d).real+A(0,E/A('.39')))/(h*(T[0](d).real+A(0,e)))
    x=mean(A('-.5')).union(mean(A('.5')))
    y=3.5;tail=A('.0005')*(7-A(t)).exp()*power_tail(160,y)
    X=x.mid()-m+x.rad()*A((2*part+1-n)/n,1/n)
    assert abs(X)*h<1
    total=A(0)
    for i,p in enumerate(T):
        if (i-.5)*h>=y:break
        lo=0 if i==0 else -.5;up=min(.5,y/h-i)
        if up<=lo:continue
        a=C(-X*h);phase=C(0,-X*(h*i)).exp();coef=[C(1)]
        for k in range(1,10):coef.append(a*coef[-1]/k)
        q=(p*CP(coef)*CP([(i*h)**2,C(0,-2*i*h*h),-h*h])).integral()
        value=(q(C(0,up))-q(C(0,lo)))*C(0,-h)
        total+=(phase*value).real-h*(up-lo)*((i+up)*h)**2*(e+2*(abs(X)*h/2)**10/3628800)
    if not total>tail and n==1:
        children=[trial(j,k,8) for k in range(8)]
        assert all(v[-1] for v in children)
        return min(children,key=lambda v:v[3]-v[4])
    assert total>tail,(j,t,x,total,tail)
    return j,t,float(x.mid()),float(total.lower()),float(tail.upper()),True
if __name__=='__main__':
    start=time.time()
    with Pool(8) as pool:results=list(pool.imap(trial,range(len(ROWS))))
    results=[v for v in results if v[1] is not None]
    assert all(v[-1] for v in results)
    print('PASS',len(results),'positive fixed-tilt inversion inequalities, conditional on global high-frequency bound')
    print('Smallest displayed margin',min(v[3]-v[4] for v in results))
    print('Elapsed',time.time()-start)
