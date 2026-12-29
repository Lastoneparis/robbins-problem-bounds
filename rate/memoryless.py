# Same question for a solvable relative: best rule of the form "accept U_k<h_k", h fixed in advance (class M). w_n for growing n against W=2.32659.
# cost: E rank = sum_k S_{k-1} int_0^{h_k} (1 + (n-k)x + sum_{i<k} (x-h_i)^+/(1-h_i)) dx, S = survival; h_n=1
import numpy as np
from math import log,sqrt
from scipy.optimize import minimize
def cost(h):
    n=len(h); S=1.;t=0.
    for k in range(n):
        a=h[k]; p=h[:k]; q=np.maximum(a-p,0)
        t+=S*(a+(n-1-k)*a*a/2+np.sum(q*q/(2*(1-p)))); S*=1-a
    return t
def grad(h):
    n=len(h);c=np.zeros(n);d=np.zeros(n);S=np.concatenate([[1.],np.cumprod(1-h[:-1])])
    g=np.zeros(n)
    for k in range(n):
        a=h[k];p=h[:k];q=np.maximum(a-p,0)
        c[k]=a+(n-1-k)*a*a/2+np.sum(q*q/(2*(1-p)))
        d[k]=1+(n-1-k)*a+np.sum(q/(1-p))
        if k: g[:k]+=S[k]*(-q/(1-p)+q*q/(2*(1-p)**2))
    T=S*c; tail=np.concatenate([np.cumsum(T[::-1])[::-1][1:],[0.]])
    g+=S*d-np.where(h<1,tail/np.maximum(1-h,1e-300),0); g[-1]=0
    return g
W=2.32659
for n in(2,5,10,20,50,100,200,400,800):
    j=n-1-np.arange(n); h0=np.minimum(1.95/(j+2.5),.9); h0[-1]=1
    r=minimize(cost,h0,jac=grad,method='L-BFGS-B',bounds=[(1e-9,.999)]*(n-1)+[(1,1)],options=dict(maxiter=300,maxfun=400,ftol=1e-13))
    d=W-r.fun; print('memoryless n %4d w_n %.6f  n*d %.3f  d/sqrt(log n/n) %.4f  n*d/log n %.4f'%(n,r.fun,n*d,d/sqrt(log(n)/n),n*d/log(n)),flush=True)
