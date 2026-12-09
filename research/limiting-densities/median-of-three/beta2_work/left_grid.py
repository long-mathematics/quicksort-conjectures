from disk import *
import os
MESH=[(a+(j+.5)*h,h) for a,b,h in [(-128,-120,1),(-120,-64,4),(-64,-32,2),(-32,-16,1),(-16,-4,.5),(-4,0,.25)] for j in range(round((b-a)/h))]
def serA(x):return tuple(map(int,x.mid().man_exp())),tuple(map(int,x.rad().man_exp()))
def serC(x):return serA(x.real),serA(x.imag)
def readA(a):return A(*a)
def readC(a):return C(readA(a[0]),readA(a[1]))
def serialize(row):
    t,h,L,R,m,values=row
    return t,h,serA(L),serA(R),m,[serC(x) for x in values]
def deserialize(row):
    t,h,L,R,m,values=row
    return t,h,readA(L),readA(R),m,[readC(x) for x in values]
def generate():
    start=time.time()
    if not os.path.exists('left_disk2500.pickle'):
        build('moments2500.pickle','left_disk2500.pickle',prec=8000,R=8,L=512,d='1.28')
    if not os.path.exists('low_disk2500.pickle'):
        build('moments2500.pickle','low_disk2500.pickle',prec=8000,R=8,L=2048,d='1.72')
    if not os.path.exists('far_disk2500.pickle'):
        build('moments2500.pickle','far_disk2500.pickle',prec=8000,R=8,L=1024,d='1.5')
    ctx.prec=450
    disk=Disk(load_coeff('left_disk2500.pickle'),R=8,L=512,d='1.28',logM=36)
    lowdisk=Disk(load_coeff('low_disk2500.pickle'),R=8,L=2048,d='1.72',logM=40)
    fardisk=Disk(load_coeff('far_disk2500.pickle'),R=8,L=1024,d='1.5',logM=38)
    rows=[]
    for j,(t,h) in enumerate(MESH):
        dd=lowdisk if t>-16 else fardisk if t<-64 else disk
        Y=max(52,.8*(-t+h/2))
        n=int(__import__('math').ceil(Y/h))*8+8
        L=dd.value(t-5*h).real;R=dd.value(t+5*h).real
        m=float(dd.jet(t)[1].real.mid())
        values=[dd.value(C(t,i*h/8)) for i in range(n+1)]
        # Every interval error is retained through the interpolation verifier.
        assert L>0 and R>0
        assert all(z.is_finite() for z in values),(j,t)
        rows.append(serialize((t,h,L,R,m,values)))
        if j%8==0:print('grid row',j,t,len(values),min(z.rel_accuracy_bits() for z in values),flush=True)
    pickle.dump(rows,open('left_grid.pickle','wb'))
    print('PASS transform grid',len(rows),'elapsed',time.time()-start)
if __name__=='__main__':generate()
