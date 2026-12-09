from disk import *
ctx.prec=450
d=Disk(load_coeff('left_disk2500.pickle'),R=8,L=512,d='1.28',logM=36)
value,mean,variance=d.jet(-128)
assert mean.real>A(-5)/4
assert mean.real<A(-1)
print('PASS strict overlap: Kprime(-128) > -5/4')
print('Kprime(-128) =',mean.real)
print('128 Ksecond(-128) =',128*variance.real)
