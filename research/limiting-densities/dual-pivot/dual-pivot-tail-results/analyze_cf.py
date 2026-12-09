"""Exploratory Fourier inversion; no error terms are certified."""
import numpy as np, sys
from scipy.integrate import simpson
inp=sys.argv[1]
T,R,I=np.loadtxt(inp,unpack=True);phi=R+1j*I
xs=np.linspace(-2,8,2001)
D=[]
for x in xs:
 z=np.exp(-1j*x*T)*phi
 D.append([simpson(np.real((-1j*T)**k*z),x=T)/np.pi for k in range(3)])
D=np.array(D); f,fp,fpp=D.T
curv=(fp/f)**2-fpp/f
print('NUMERICAL ONLY',inp)
print('phi last',abs(phi[-1]))
print('min curvature where f>1e-8',np.min(curv[f>1e-8]))
print('min curvature where f>1e-6',np.min(curv[f>1e-6]))
for x in [-1.5,-1,-.5,0,.5,1,2,3,4,5,6,7,8]:
 i=np.argmin(abs(xs-x)); print(x, f[i],fp[i],curv[i])
idx=np.argmax(f);print('mode approx',xs[idx],'height',f[idx])
np.savetxt(inp.replace('.txt','_density.txt'),np.c_[xs,D,curv],header='x f fprime fsecond curvature')
