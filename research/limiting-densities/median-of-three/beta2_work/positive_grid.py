from left_grid import serialize,deserialize
from disk import *
import os
from math import ceil
MESH=[(a+(j+.5)*h,h) for a,b,h in [(0,3,.25),(3,5,.125),(5,10,.0625),(10,13,.03125)] for j in range(round((b-a)/h))]
def Y(t):
    for endpoint,y in [(3,52),(4,40),(5,20),(6,10),(7,5)]:
        if t<=endpoint:return y
    return 4
def generate():
    start=time.time()
    if not os.path.exists('low_positive_disk2500.pickle'):
        build('moments2500.pickle','low_positive_disk2500.pickle',prec=10000,R=9,L=8192,d='2.1')
    if not os.path.exists('right_disk2500.pickle'):
        build('moments2500.pickle','right_disk2500.pickle',prec=10000,R=14,L=512,d='.25')
    ctx.prec=1100
    low=Disk(load_coeff('low_positive_disk2500.pickle'),R=9,L=8192,d='2.1',logM='64.05')
    high=Disk(load_coeff('right_disk2500.pickle'),R=14,L=512,d='.25',logM=560)
    rows=[]
    for j,(t,h) in enumerate(MESH):
        dd=low if t<7 else high
        n=ceil(Y(t-h/2)/h)*8+8
        L=dd.value(t-5*h).real;R=dd.value(t+5*h).real
        m=float(dd.jet(t)[1].real.mid())
        values=[dd.value(C(t,i*h/8)) for i in range(n+1)]
        assert L>0 and R>0 and all(z.is_finite() for z in values)
        rows.append(serialize((t,h,L,R,m,values)))
        if j%8==0:print('positive grid',j,t,len(values),min(z.rel_accuracy_bits() for z in values),flush=True)
    pickle.dump(rows,open('positive_grid.pickle','wb'))
    print('PASS positive transform grid',len(rows),'elapsed',time.time()-start)
def regenerate(indices):
    rows=pickle.load(open('positive_grid.pickle','rb'));ctx.prec=1100
    low=Disk(load_coeff('low_positive_disk2500.pickle'),R=9,L=8192,d='2.1',logM='64.05')
    high=Disk(load_coeff('right_disk2500.pickle'),R=14,L=512,d='.25',logM=560)
    for j in indices:
        t,h=MESH[j];dd=low if t<7 else high
        n=ceil(Y(t-h/2)/h)*8+8
        L=dd.value(t-5*h).real;R=dd.value(t+5*h).real
        m=float(dd.jet(t)[1].real.mid())
        values=[dd.value(C(t,i*h/8)) for i in range(n+1)]
        rows[j]=serialize((t,h,L,R,m,values))
        print('Regenerated positive row',j,t,flush=True)
    pickle.dump(rows,open('positive_grid.pickle','wb'))
if __name__=='__main__':generate()
