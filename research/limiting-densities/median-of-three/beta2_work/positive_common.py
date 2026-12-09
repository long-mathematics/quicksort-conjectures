from positive_grid import *
from math import factorial
ctx.prec=180
ROWS=pickle.load(open('positive_grid.pickle','rb'))
def err(a,r):
    R=A(r);e=a*R/(5-R)
    for i in range(1,9):e*=(R*R+(A(i)/8)**2)/(25-(A(i)/8)**2)
    return e.upper()
def interpolate(j):
    t,h,L,R,m,values=deserialize(ROWS[j]);r=values[0].real
    a=(L*(5*A(m)*h).exp()+R*(-5*A(m)*h).exp())/r
    assert a<10,(j,t,a)
    u=[z/r*C(0,-A(m)*(i*h/8)).exp() for i,z in enumerate(values)]
    nodes=[C(0,A(i)/8) for i in range(-8,9)]
    T=[CP.interpolate(nodes,[u[k] if k>=0 else u[-k].conjugate() for k in range(i-8,i+9)],algorithm='barycentric') for i in range(0,len(values)-8,8)]
    return t,h,r,m,T,err(a,'.711'),err(a,'.9')
def power_tail(c,Y0):
    w=A(Y0)/A(c).sqrt();J=A.pi()/2-w.atan()
    for k in range(2,6):
        B=J;J=((2*k-3)*B-w/(1+w*w)**(k-1))/(2*k-2)
    return A(c)**A('1.5')*(B-J)

