from disk import *
ctx.prec=1100
d=Disk(load_coeff('right_disk2500.pickle'),R=14,L=512,d='.25',logM=560)
for t in [7,13]:
    M,mean,var=d.jet(t)
    if t==7:assert mean.real<A(87)/8
    print('Kprime('+str(t)+') =',mean.real.str(50))
    print('Ksecond('+str(t)+') =',var.real.str(50))
print('PASS positive finite inversion range overlaps original compact certificate')
