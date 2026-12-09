from flint import arb as A,ctx
ctx.prec=100
c=A(12)/7-A('.29')
assert A('2.2')/(c+A('2.2')/40)>A('1.48')
assert A('2.15')/(c+A('2.15')/128)>A('1.49')
def gauss_bad(child):
    z=(128-2*child)*(c/128).sqrt()
    return (-(z*z)/2).exp()*2/(z*(2*A.pi()).sqrt())
assert gauss_bad(40)<A('1e-6')
assert 2*c*A('1.48')*(1-A('1e-6'))-2>A('2.15')
assert gauss_bad(32)<A('2e-11')
eta=A('.08');delta=A('1e-11');bad=A('2e-11')
assert (-32*delta).exp()+bad*(32*eta).exp()<1
assert A('.29')-A('.256')+A('.256')*delta/eta<A('.0341')
assert delta*A('.115')/eta<A('2e-11')

def gauss_power(k,a):
    # Integral_0^infty q^(2k) e^(-a q^2) dq.
    val=A.pi().sqrt()/(2*a.sqrt())
    for j in range(1,k+1):val*=A(2*j-1)/(2*a)
    return val
Q=A('.8')*A(128).sqrt();aa=A('.14');bb=A('.115')
tail=A.pi().sqrt()/(4*aa**A('1.5'))*(Q*aa.sqrt()).erfc()+Q*(-aa*Q*Q).exp()/(2*aa)
main=gauss_power(1,aa)-tail
D=A('.0341');P=A('.05')/A(128).sqrt()
phase=(D*gauss_power(2,bb)+2*D.sqrt()*P*gauss_power(3,bb)+P*P*gauss_power(4,bb))/2
excess=2*(gauss_power(1,bb-A('2e-11'))-gauss_power(1,bb))
H=A(40)+A(160)/128;X=Q*Q/H;power=10*X/(1+X)
high=Q**3*(1+X)**(-5)/(power-3)
margin=main-phase-excess-high
assert margin>1
print('PASS Brascamp-Lieb continuation and stopped-tree constants')
print('Gaussian main:',main)
print('Phase loss:',phase)
print('Bad-leaf loss:',excess)
print('High-frequency cost:',high)
print('Positive inversion margin:',margin)
