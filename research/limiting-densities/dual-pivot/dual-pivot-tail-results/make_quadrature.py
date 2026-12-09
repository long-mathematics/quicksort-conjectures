"""Generate floating-point Dirichlet quadrature for exploratory calculations."""
import sys, numpy as np
from scipy.special import roots_jacobi, roots_legendre
n=int(sys.argv[1]); out=sys.argv[2]
u,wu=roots_jacobi(n,1,0);u=(u+1)/2;wu=wu/2
v,wv=roots_legendre(n);v=(v+1)/2;wv=wv/2
q=[]
for i,x in enumerate(u):
 for j,y in enumerate(v):
  d=np.array([x,(1-x)*y,(1-x)*(1-y)])
  b=1+(d[0]+d[1])*(d[1]+2*d[2])+1.9*np.sum(d*np.log(d))
  q.append([*d,wu[i]*wv[j],b])
np.savetxt(out,q,header=str(len(q)),comments='',fmt='%.17g')
