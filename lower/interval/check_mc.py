"""Random checks of cert.cpp: Monte Carlo of the tilted Poisson law at a random point p of a random cell (own sampling, by thinning);
the cell bound must exceed the point value."""
import numpy as np, subprocess, sys
rng=np.random.default_rng(int(sys.argv[1])); L=2.2202; c=.3
g=lambda y: np.where(y<=2,1-y/3,4/(3*np.maximum(y,1e-9)**2))
bad=0; worst=[]
for it in range(int(sys.argv[2])):
    kind=int(rng.integers(1,3)); kase=int(rng.integers(0,3)); ramp=int(rng.integers(0,2)); T=7. if kind==1 else 5.
    ua=rng.uniform(0,2.0) if kase else 0; du=rng.choice([.01,.05,.2]) if kase else 0; da=rng.uniform(0,1.5); dd=rng.choice([.01,.05,.2]); th=float(rng.choice([0,.7,1.4,3])) if kase else 0
    za,zb={0:(0,0),1:(0,.8),2:(.8,1.5)}[kase]
    if kase: dz=rng.choice([.01,.05,.2]); za=rng.uniform(za,zb-dz); zb=za+dz
    u=rng.uniform(ua,ua+du); z=rng.uniform(za,zb); d=rng.uniform(da,da+dd); t=u+d; W=60.; psi=(lambda y: np.exp(-y)) if kind==1 else g
    lam=np.expm1(t); lm=.5*(np.expm1(ua+da)+np.expm1(ua+du+da+dd)); r1=max(c,lm+4/3); r2=max(c,lm+1); H1=2*np.sqrt(c*r1); H2=2*np.sqrt(c*r2)
    n=4000; vals=np.zeros(n)
    wl=(np.arange(80)+.5)/40; wh=2+(np.arange(160)+.5)*.05*4/np.sqrt(1+lam); hh=.05*4/np.sqrt(1+lam); w=np.r_[wl,wh]
    far=lam*4/(3*W)                                    # atoms above W: mean only
    for i in range(n):
        y=[]
        if kase:                                       # old atoms: arrival time s<u, density e^{u-s} at time u, level at arrival >= l1 (mid)
            M=np.expm1(u)*W*np.exp(d)*(np.exp(th)); k=rng.poisson(M); Y=rng.uniform(0,W*np.exp(d),k); s=-np.log(1-rng.random(k)*(1-np.exp(-u)))
            h=(Y<z)-psi(Y); keep=rng.random(k)<np.exp(th*(h-1))
            if kase==2: keep&=Y*np.exp(u-s)>=.8
            y.append(Y[keep]*np.exp(-d))
        k=rng.poisson(np.expm1(d)*W); Y=rng.uniform(0,W,k); s=-np.log(1-rng.random(k)*(1-np.exp(-d))); lev=.8 if kase==1 else 1.5
        y.append(Y[Y*np.exp(d-s)>=lev]); 
        if kase: y.append(np.array([z*np.exp(-d)]))
        y=np.sort(np.concatenate(y)); Z=w-4/3-g(w)+np.searchsorted(y,w)-g(y).sum()-far
        if ramp: Z=Z+c+np.where(w<2,-np.maximum(H1-r1*(2-w),0),np.maximum(H2-r2*(w-2),0))
        vals[i]=np.maximum(Z[:80],0).sum()/40+np.maximum(-Z[80:],0).sum()*hh
    out=subprocess.run(['./cert','point',str(kind),str(ramp),str(T),str(kase),str(th)]+[repr(float(x)) for x in (ua,ua+du,za,zb,da,da+dd)]+['60'],capture_output=True,text=True).stdout.split()
    pt=subprocess.run(['./cert','point',str(kind),str(ramp),str(T),str(kase),str(th)]+[repr(float(x)) for x in (u,u,z,z,d,d)]+['120'],capture_output=True,text=True).stdout.split()
    m,se=vals.mean(),vals.std()/n**.5; q,qp=float(out[1]),float(pt[1]); ok=q>m-3*se and qp>m-3.5*se-(.004 if ramp else 0)*0; bad+=not ok
    print("kind",kind,"case",kase,"ramp",ramp,"th",th,"t %.2f"%t,"MC %.4f(%.4f) point %.4f cell %.4f"%(m,se,qp,q),"" if ok else "BAD")
print("bad",bad)
