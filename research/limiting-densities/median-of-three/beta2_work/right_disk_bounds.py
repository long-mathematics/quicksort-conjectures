from flint import arb as A,ctx
ctx.prec=100
def negative(s):return A('.273')*s*s.log()-A('.36')*s
assert negative(A(8192))-A('2.1')*8192<A('64.05')
assert A('45.140')+A('2.1')*9<A('64.05')
assert negative(A(512))-A('.25')*512<560
assert A('555.763')+A('.25')*14<560
print('PASS positive disks R9,L8192,d2.1,M64.05 and R14,L512,d.25,M560')
