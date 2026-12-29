import numpy as np, sys
from scipy.optimize import minimize
from scipy.interpolate import PchipInterpolator as P
te=np.array([0,.08,.2,.35,.5,.75,1,1.4,1.9,2.5,3.2,4.2,6]); gx,gw=np.polynomial.legendre.leggauss(16); X=(gx+1)/2;G=gw/2
def B(be,s): return P(te,be)(np.minimum(s,te[-1]))
def loss(be,T,h,c1,c2,c0):
    s=(np.arange(int(round(T/h)))+.5)*h; b=B(be,s); H=np.cumsum(b)*h; sv=np.exp(-(H-b*h/2))
    a=0.
    for i in range(len(s)):
        L=b[i]*X; w=np.full(i+1,h); w[-1]=h/2
        m=L+np.maximum(L[:,None]*np.exp(s[i]-s[:i+1])[None]-b[None,:i+1],0)@w
        a+=sv[i]*b[i]*h*(G@(c1*m+c2*m*m))
    return a+c0
C={'r':(1,0,1,1.9469),'a':(4,1,2,2.770),'b':(3,1,1,2.72),'f':(0,1,0,2.96439)}
c1,c2,c0,b0=C[sys.argv[1]]
f=lambda be:1e3 if min(be)<1.2 else loss(be,14,.05,c1,c2,c0)
start=np.array([2.21,2.3,2.42,2.55,2.66,2.8,2.92,3.02,3.08,3.08,3.08,3.08,3.08])*(1 if sys.argv[1]!='r' else .67)
r=minimize(f,start,method='L-BFGS-B',options=dict(maxiter=25))
o=[loss(r.x,18,h,c1,c2,c0) for h in(.04,.02,.01)]; k=[loss(np.full(len(te),b0),24,h,c1,c2,c0) for h in(.04,.02)]
print(sys.argv[1],'curve',np.round(o,6),'extrap',round((4*o[2]-o[1])/3,5),'| constant',round((4*k[1]-k[0])/3,5),np.round(r.x,4).tolist(),flush=True)
