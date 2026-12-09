from disk import *
ctx.prec=400
d=Disk(load_coeff('disk1000.pickle'))
c=A('0.28');shift=A('0.3');beta=A(12)/7
def bound(s):return c*s*s.log()-shift*s
for j in range(64,256):
    l=A(j)/8;r=A(j+1)/8
    val=d.jet(-r)[0].real
    assert val.log()<bound(l),(l,val.log(),bound(l))
assert (beta-c)*A(2).log()-1<0
H=-A(1)/4*(A(1)/4).log()-A(3)/4*(A(3)/4).log()
excess=A('.3')+A('.02')*8*A(8).log()+A('.3')*8
assert excess<A('3.1')
assert 32*((beta-c)*H-1)+excess<0
print('PASS: K(-s) <= .28 s log(s)-.3 s for s>=8')
print('Real disk bound with R=8,L=512,d=1.375,M=37:')
assert bound(A(512))-A('1.375')*512<37
assert A('25.364')+A('1.375')*8<37
