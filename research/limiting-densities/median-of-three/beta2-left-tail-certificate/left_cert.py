from left_grid import *
from multiprocessing import Pool
from math import factorial,ceil
ctx.prec=140
ROWS=pickle.load(open('left_grid.pickle','rb'))
def err(a,r):
    R=A(r);e=a*R/(5-R)
    for i in range(1,9):e*=(R*R+(A(i)/8)**2)/(25-(A(i)/8)**2)
    return e.upper()
def interpolate(j):
    t,h,L,R,m,values=deserialize(ROWS[j])
    r=values[0].real
    a=(L*(5*A(m)*h).exp()+R*(-5*A(m)*h).exp())/r
    assert a<10,(j,a)
    u=[z/r*C(0,-A(m)*(i*h/8)).exp() for i,z in enumerate(values)]
    nodes=[C(0,A(i)/8) for i in range(-8,9)]
    T=[CP.interpolate(nodes,[u[k] if k>=0 else u[-k].conjugate() for k in range(i-8,i+9)],algorithm='barycentric') for i in range(0,len(values)-8,8)]
    return t,h,m,T,err(a,'.711'),err(a,'.9')

def checkrow(j):
    t,h,m,T,e,E=interpolate(j)
    B=A(0,e);ee=C(B,B)
    ps=[[p,p.derivative(),p.derivative().derivative(),p.derivative().derivative().derivative()] for p in T]
    de=[C(A(0,E*factorial(k)/A('.18')**k),A(0,E*factorial(k)/A('.18')**k)) for k in range(4)]
    def deriv(i,z,k=2):
        v=[ps[i][l](z)+de[l] for l in range(k+1)]
        a=v[1]/v[0]
        if k==1:return a.real/h
        b=v[2]/v[0]-a*a
        if k==2:return b.real/h**2
        return (v[3]/v[0]-3*a*b-a**3).real/h**3
    def var(a,b,n):
        d=A((a+b)/2,(b-a)/2);s=-t-h*d
        v=deriv(0,C(d));z=s*v
        ok=z<A('.29')
        if t<-32:ok=ok and z>A('.256')
        if t<-40:ok=ok and z<A('.29')-A('1.2')/s
        if ok:return
        assert n<20,('variance',j,s,z)
        mid=(a+b)/2;var(a,mid,n+1);var(mid,b,n+1)
    var(-.5,.5,0)
    def run(i,a,b,l,u,n):
        d=A((a+b)/2,(b-a)/2);s=-(t+h*d)
        z=C(d,A((l+u)/2,(u-l)/2));y=(i+z.imag)*h
        left=t<-32 and (i+l)*h<=.8001*(-t-a*h)
        H=160+40*s
        if i==0:
            v=deriv(0,z)
            ok=v>10/H
            if left:ok=ok and v*s>A('.23') and v*s<A('.28') and abs(deriv(0,z,3)*s*s)<A('.30')
            if ok:return
        else:
            p=(T[i](z)+ee)/(T[0](d).real+B);L=abs(p)
            ok=L*(1+y*y/H)**5<1
            if left and ok:
                d0=d.mid();y0=y.mid();z0=C(d0,z.imag.mid())
                f=(ps[i][1](z)+de[1])/(T[i](z)+ee)
                arg=((T[i](z0)+ee)*C(0,-y0*deriv(0,C(d0),1)).exp()).arg()+(d-d0)*(f.imag-h*y*deriv(0,C(d)))+(y-y0)*(f.real/h-deriv(0,C(d),1))
                ok=L<(-A('.115')*y*y/s).exp() and L>(-A('.14')*y*y/s).exp() and abs(arg)<A('.05')*y**3/s**2
            if ok:return
        assert n<28,('CF',j,i,s,y,left,(L if i else v),(arg if 'arg' in locals() else None))
        if b-a>u-l:
            c=(a+b)/2;run(i,a,c,l,u,n+1);run(i,c,b,l,u,n+1)
        else:
            c=(l+u)/2;run(i,a,b,l,c,n+1);run(i,a,b,c,u,n+1)
    ymax=max(52,.8001*(-t+h/2)) if t<-32 else 52
    try:
        for i in range(len(T)):
            if (i-.5)*h>=ymax:break
            run(i,-.5,.5,0 if i==0 else -.5,min(.5,ymax/h-i),0)
        assert (len(T)-.5)*h>=ymax
    except Exception as exc:return j,str(exc)
    return j,'ok'
if __name__=='__main__':
    start=time.time()
    with Pool(8) as pool:
        for j,result in pool.imap_unordered(checkrow,range(len(ROWS))):
            print(j,result,flush=True)
            assert result=='ok'
    print('PASS all',len(ROWS),'left-tail seed rectangles; elapsed',time.time()-start)
