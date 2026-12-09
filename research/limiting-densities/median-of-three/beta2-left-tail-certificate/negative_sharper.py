from disk import *
ctx.prec=400
d=Disk(load_coeff('wide_disk1000.pickle'),R=8,L=512,d='1.375',logM=37)
c=A('0.273');shift=A('0.36');beta=A(12)/7
def bound(s):return c*s*s.log()-shift*s
for j in range(128,512):
    l=A(j)/8;r=A(j+1)/8
    val=d.jet(-r)[0].real
    assert val.log()<bound(l),(l,val.log(),bound(l))
assert (beta-c)*A(2).log()-1<0
H=-A(1)/4*(A(1)/4).log()-A(3)/4*(A(3)/4).log()
excess=A('.3')+A('.027')*16*A(16).log()+A('.36')*16
assert 64*((beta-c)*H-1)+excess<0
print('PASS: K(-s) <= .273 s log(s)-.36 s for s>=16')
print('Real disk bound with R=8,L=512,d=1.28,M=36:')
assert bound(A(512))-A('1.28')*512<36
assert A('25.364')+A('1.28')*8<36
assert bound(A(2048))-A('1.72')*2048<40
assert A('25.364')+A('1.72')*8<40
print('PASS extra low-tilt disk R=8,L=2048,d=1.72,M=40')
assert bound(A(1024))-A('1.5')*1024<38
assert A('25.364')+A('1.5')*8<38
print('PASS extra far-left disk R=8,L=1024,d=1.5,M=38')
