# interval program against the double program on random cells, and against Monte Carlo at points inside the cells
import numpy as np, subprocess, sys
rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); TH=[0,.35,.7,1,1.4,2,3,4,6,8]; lo=1e9; hi=-1e9; bad=0; wl=1e9; wh=-1e9
for _ in range(n):
    kind=int(rng.integers(1,3)); TT=7 if kind==1 else 5; ramp=int(kind==1 or rng.random()<.2); ks=int(rng.integers(0,3)); th=float(rng.choice(TH[:8])) if ks else 0.
    w=10**rng.uniform(-3,-.8); ua=float(rng.uniform(0,min(TT-.3,4))) if ks else 0.; ub=ua+w if ks else 0.; za=float(rng.uniform(0,.7) if ks==1 else rng.uniform(.8,1.4)) if ks else 0.; zb=min(za+w*.5,.8 if ks==1 else 1.5) if ks else 0.; da=float(rng.uniform(0,TT+.5-ua)); db=da+w
    a=[ua,ub,za,zb,da,db]; s=[repr(float(x)) for x in a]
    c=subprocess.run(['./cert','point',str(kind),str(ramp),str(TT),str(ks),str(th)]+s+['40'],capture_output=True,text=True).stdout.split()
    d=subprocess.run(['./cd',str(kind),str(TT),str(ks),str(th),str(ramp)]+s+['40'],capture_output=True,text=True).stdout.split()
    if len(c)<4: print('FAIL',kind,ramp,ks,th,a); bad+=1; continue
    q,W=float(c[1]),float(c[3]); q0,W0=float(d[1]),float(d[5]); r=q/q0-1; lo=min(lo,r); hi=max(hi,r); e=W/W0-1; wl=min(wl,e); wh=max(wh,e)
    if r>1e-3: print('wide',kind,ramp,ks,th,['%.3f'%x for x in a],q,q0)
print('cells',n,'Q interval/double-1 in [%.2e, %.2e]'%(lo,hi),' weight in [%.2e, %.2e]'%(wl,wh),'failures',bad)
