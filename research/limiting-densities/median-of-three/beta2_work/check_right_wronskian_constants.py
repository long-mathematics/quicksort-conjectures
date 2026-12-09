"""Outward-rounded scalar checks for beta2_right_tail_wronskian.md.

These checks do not replace the finite transform seeds or high-frequency
certificate. Monotonicity arguments in the proof reduce all unbounded scalar
inequalities to the endpoints checked here.
"""
from flint import arb as A, ctx

if not __debug__:
    raise SystemExit("Assertions must be enabled")

ctx.prec = 180
beta = A(12)/7
gamma = A.const_euler()
pi = A.pi()
T = A(13)
Y = A(7)/4
lam = A(12).sqrt()*(T/2).exp()/T
lam12 = A(12).sqrt()*A(6).exp()/12
psi3 = A(3)/2-gamma
psi1_3 = pi*pi/6-A(5)/4
ad = 3-beta*(1+A(12).sqrt().log())
D0 = beta*lam.log()+ad-1/T

# Small-argument derivative bounds.
small_var = ((A('.09')*A('.25')**2).exp()
             +(A('.3')*A('.15')*A('1.15').log()).exp()-2)/A('.15')**2
assert small_var < 1
assert A('1.5')*beta*beta+A('.45')/A(10).log()**2 < A('4.5')
assert A('.172')+4*beta*beta*(-A(3)).exp() < beta*(2*A(10).log()-3)
assert 1-beta*beta/A('4.5') > 0

# Pointwise lower mean contradiction, valid from t=12.
At12 = -ad+A(1)/12
assert 2*beta*psi3-2*At12 > A('1.30')
R12 = 6*lam12
omitted = (-R12).exp()*(R12+1+3/lam12*(R12**3+3*R12**2+6*R12+6))
assert omitted < A('.1')/lam12

# Real concentration and its monotone endpoint comparisons.
assert D0/lam < A('.045')
assert T/lam < A('.074')
assert beta/2 < D0*(A('.5')-1/T)
ldeficit = D0+1-2/T
assert ldeficit/lam < A('.06')
assert beta/2+3/T**2 < ldeficit*(A('.5')-1/T)
assert 2*(1-(-A('.5')).exp())-A('.045') > A('.74')
assert A('.93')*lam-A('2.88') > A('.91')*lam
assert A('.74')*lam-A('2.88') > A('.72')*lam

# Gamma integral used for A0 <= 1/.975.
gcheck = (-beta*lam.log()+ad
          +beta*(3-2*gamma-2*A('.93').log())
          +9/(A('.93')*lam)*((lam.log()-psi3)**2+psi1_3))
assert gcheck < A('-5.2')
assert 4/A('.74')*(-A('.074')*lam).exp() < A('.00002')
A0tail = A('.6')*lam**2*(A('1.05')*lam+1)*(-A('.74')*lam).exp()
assert A0tail < A('1e-30')
assert 1/A('.975')+A('.00002')+A0tail < A('1.03')
assert (A('1.05')+1/lam)*A('1.03') < A('1.05')**2

# A1 kernel coefficient and the correction from extending a signed integral.
b1 = 2*beta/A('.91')**2
b0 = beta/A('.91')**2*(2*A('.91').log()-5+2*gamma)
assert b1 < A('4.15')
rate = A('.91')*lam
x = A('.22')
tail1 = (-rate*x).exp()*(x/rate+1/rate**2)
tail2 = (-rate*x).exp()*(x*x/rate+2*x/rate**2+2/rate**3)
signed_correction = beta*lam**2*(2*tail2+3*tail1)
assert signed_correction < A('1e-10')
middle = 12/A('.72')**2*(1+A('.072')*lam)*(-A('.072')*lam).exp()
assert middle < A('.001')
assert b0+A('.001')+A('1e-10') < -8

# Conditional small-child exponential moment.
assert 2/(A('.93')-1/lam)**3 < A('2.537')
rate = A('.74')*lam-1
mid_moment = (A('1.2')*lam**3*(-rate/10).exp()
              *(A('.01')/rate+A('.2')/rate**2+2/rate**3))
assert mid_moment < A('.002')
assert A('.3')*lam**5*(-A('.703')*lam).exp() < A('.001')
assert A('2.537')+A('.002')+A('.001') < A('2.6')

# Wronskian coefficients and forcing.
assert beta/12+A(1)/144 < A('.15')
assert 2*beta/T+4/T**2 < A('.29')
assert A('.6')+A('.29')/lam < A('.602')
assert (1+(Y/2).cos()/(1+(Y/T)**2))*A('.94') > A('1.53')
assert (A('.5')*(A('.6')+beta/(T*lam))+A('1.05')/T**2) < A('.307')
assert (beta/T+3/T**2)/lam < A('.001')
assert A('1.05')/2+A('.041') < A('.6')
central = A('.94')*(A('.5')-1/T-A('.75')/lam)/(1+36/(lam*T*T))
whole = A('.94')*((Y/2).sin()/Y-1/T)/(1+(Y/T)**2)
assert central > A('.393')
assert whole > A('.333')
assert A('.393')-A('.041') > A('.32')
assert A('.333')-A('.041') > A(1)/6
Hmin_coeff = (-A('5.76')).exp()*6**6/Y**6
assert Hmin_coeff > 5
tiny = (A('.037')*lam**9+A('.077')*lam**7+A('.516')*lam**6)*(-A('.74')*lam).exp()
assert tiny < A('.001')
force = (A('.6')+A('.15')/lam)*(A('4.15')*lam.log()-8)+A('.308')
allow = A('.04')*(A('1.53')*lam-A('2.4'))
assert force < allow
assert A('2.49')/lam < A('.04')*A('1.53')

# Elementary bound for |F'(a+ir)|/(|P(a+ir)|M(a)).
Plog = 2/T+beta*(1+T.log()+2*Y/T)
assert Plog < T
assert A('1.05')+1/lam+T/lam < 2

# Inversion and overlap with the separately proved high-frequency envelope.
def gaussian_second(a):
    return pi.sqrt()/(4*a**A('1.5'))

aa=A('.2625'); bb=A('.1965'); cc=A('.16')
main = gaussian_second(aa)*(6*aa.sqrt()).erf()-6*(-36*aa).exp()/(2*aa)
phase = A('1.05')**2/(1152*lam)*(105*pi.sqrt()/(32*bb**A('4.5')))
error = A('.041')/(2*(bb-cc))*(gaussian_second(cc)-gaussian_second(bb))
lowtail = 72*(-A('5.76')).exp()
hint = 5*pi*A(160)**A('1.5')/256
high = lam**A('1.5')*A('.0005')*(-A(6)).exp()*hint
margin = main-phase-error-lowtail-high
assert margin > A('1.6247')
Hboundary = Hmin_coeff/lam**3
highboundary = A('.0005')*(-A(6)).exp()*(1+Y*Y/160)**-5
assert Hboundary < highboundary
assert 1-3*(A('.5')-1/T) < 0
assert A('1.5')*(A('.5')-1/T)-1 < 0

print('PASS: Beta2 right-Wronskian scalar inequalities')
print('lambda13',lam)
print('forcing',force,'allowed',allow)
print('inversion margin',margin)
print('boundary ratio',Hboundary/highboundary)
