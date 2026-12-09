"""Extra Dh seed on 7<=t<=8 and 3.5<=y<=25."""
from disk import *
from left_grid import serialize
import os
from multiprocessing import Pool

def generate():
    ctx.prec=600
    d=Disk(load_coeff('low_positive_disk2500.pickle'),R=9,L=8192,d='2.1',logM='64.05')
    rows=[];h=1/16
    for j in range(16):
        t=7+(j+.5)*h
        L=d.value(t-5*h).real;R=d.value(t+5*h).real
        m=float(d.jet(t)[1].real.mid())
        vals=[d.value(C(t,i*h/8)) for i in range(25*128+9)]
        rows.append(serialize((t,h,L,R,m,vals)))
        print('Extra Dh row',j,t,flush=True)
    pickle.dump(rows,open('positive_D_seed.pickle','wb'))

def check(j):
    try:return pc.checkrow(j,25)
    except Exception as exc:return j,str(exc)

if __name__=='__main__':
    start=time.time()
    if not os.path.exists('positive_D_seed.pickle'):generate()
    import positive_common as cm
    import positive_cert as pc
    rows=pickle.load(open('positive_D_seed.pickle','rb'))
    cm.ROWS=rows;pc.ROWS=rows
    ctx.prec=180
    with Pool(8) as pool:
        for j,result in pool.imap_unordered(check,range(len(rows))):
            print(j,result,flush=True);assert result=='ok'
    print('PASS Dh seed 7<=t<=8, 3.5<=y<=25; elapsed',time.time()-start)
