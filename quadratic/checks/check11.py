# Independent check of low13 (N=2): solves the modified problem itself for sampled outside batches on a fine position grid
# and compares conditional means, norms and minima with the tables.  usage: check11.py LOSS K W rnum D0 J nsub samples seed [q]
import sys,subprocess,os,math,numpy as np
LOSS,K,W,rn,D0,J,nsub,ns,seed=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]),int(sys.argv[8]),int(sys.argv[9])
Q=int(sys.argv[10]) if len(sys.argv)>10 else 6
PP=float(os.environ.get('PP','1'));N=2;r=rn/1024;be,ga=(3,2) if LOSS else (2,1);T=J*(-math.log(r))-1e-9;exe=os.environ.get('EXE','../lower/low13')
out=subprocess.run([exe]+[str(z) for z in(LOSS,K,N,W,rn,D0,T,nsub,PP)],capture_output=True,text=True,env=dict(os.environ,DUMP='1'))
tab={}
for l in out.stderr.splitlines():
    if l[:2]=='T ':
        a,b,c=l.split('|');a=a.split();tab[int(a[1]),tuple(map(int,a[3:]))]=(list(map(float,b.split())),list(map(float,c.split())))
print(out.stdout.strip())
top=np.array([W*r**(K-i) for i in range(K+1)]);bot=np.r_[0,top[:-1]];hh=top-bot
# state index 0 = bin 0;  1+(i-1)Q+sub = bin i;   y points: bin 0 also has Q points
P=1+K*Q;binp=np.r_[0,np.repeat(np.arange(1,K+1),Q)];sub=np.r_[0,np.tile(np.arange(Q),K)]
yb=np.repeat(np.arange(K+1),Q);ysub=np.tile(np.arange(Q),K+1);y=bot[yb]+hh[yb]*(ysub+.5)/Q;wy=hh[yb]/Q;ys=np.where(yb==0,0,1+(yb-1)*Q+ysub);Y=len(y)
def C(n,z,s):
    G=s*n+z;return G*G-s*(s-1)*n+z+be*G+ga
# number of lumps below y: 1 / 0, and 1/2 marks a tie (same sub-point): mean of both
below=np.where(yb[None,:]>binp[:,None],1.,0.);own=(yb[None,:]==binp[:,None])&(yb[None,:]>0);below[own]=np.where(ysub[None,:]>sub[:,None],1.,np.where(ysub[None,:]==sub[:,None],.5,0.))[own]
def mn(nb,q,s,v): # nb array of (possibly tied) counts; ties averaged
    z=q*y;res=0
    lo=np.floor(nb);fr=nb-lo;return (1-fr)*np.minimum(C(lo,z,s),v)+fr*np.minimum(C(lo+1,z,s),v)
n2=below[:,None,:]+below[None,:,:]
two=(below[:,None,:]==.5)&(below[None,:,:]==.5)
def rhs(v0,v1,v2,q,s):
    i=1/s;z=q*y
    d0=(wy*np.minimum(C(0,z,s),i*v1[ys]+(1-i)*v0)).sum()-wy.sum()*v0
    m1=i*v2[:,ys]+(1-i)*v1[:,None];d1=(wy*mn(below,q,s,m1)).sum(1)-wy.sum()*v1
    # full lists: arrival in a bin >= top bin dropped, otherwise one of the top bin dropped (random if two)
    B1=binp[:,None,None];B2=binp[None,:,None];tb=np.maximum(B1,B2);yy=yb[None,None,:]
    keep1=v2[:,ys][:,None,:];keep2=v2[:,ys][None,:,:] # {x1,y}, {x2,y}
    new=np.where(B1<B2,keep1,np.where(B1>B2,keep2,.5*(keep1+keep2)));new=np.where(yy>=tb,v2[:,:,None],new)
    m2=i*new+(1-i)*v2[:,:,None];M=mn(n2,q,s,m2)
    if two.any():
        zz=np.broadcast_to(z,n2.shape);t=.25*np.minimum(C(np.floor(n2)-1,zz,s),m2)+.5*np.minimum(C(np.floor(n2),zz,s),m2)+.25*np.minimum(C(np.floor(n2)+1,zz,s),m2);M=np.where(two,t,M)
    return d0,d1,(wy*M).sum(2)-wy.sum()*v2
rng=np.random.default_rng(seed);acc={}
sj=lambda j:max(1.,((r**-(j+1)-1)/D0)**PP)
up=top[binp]
for it in range(ns):
    s=sj(J);v0=ga;v1=ga+(1+be)*s*np.exp(-up);v2=ga+(1+be)*s*(np.exp(-up)[:,None]+np.exp(-up)[None,:])+2*s*s*np.exp(-np.maximum(up[:,None],up[None,:]))
    v0=min(v0,C(0,W,s));v1=np.minimum(v1,C(1,W,s));v2=np.minimum(v2,C(2,W,s))
    for j in range(J-1,-1,-1):
        s1,s=s,sj(j)
        if s1>s:
            p=s/s1;v2=p*p*v2+p*(1-p)*(v1[:,None]+v1[None,:])+(1-p)**2*v0;v1=p*v1+(1-p)*v0
        # entering batch
        De=r**-(j+1)-1;nn=rng.poisson(De*hh[K]);pos=1+(K-1)*Q+rng.integers(0,Q,nn);p=1/s
        pk=[math.comb(nn,a)*p**a*(1-p)**(nn-a) for a in range(nn+1)]
        sh=np.where(binp<=1,0,np.arange(P)-Q);sh=np.maximum(sh,0)
        one=v1[pos].mean() if nn else 0;pair=(v2[np.ix_(pos,pos)].sum()-v2[pos,pos].sum())/(nn*(nn-1)) if nn>1 else 0
        p0=pk[0];p1=pk[1] if nn>0 else 0
        w0=p0*v0+p1*one+(1-p0-p1)*pair
        w1=p0*v1[sh]+(1-p0)*(v2[sh][:,pos].mean(1) if nn else 0)
        w2=v2[np.ix_(sh,sh)]
        v0=min(w0,C(0,r*W,s));v1=np.minimum(w1,C(1,r*W,s));v2=np.minimum(w2,C(2,r*W,s))
        nt=6
        dt=(1-r)/nt
        for a in range(nt): # RK4 backward, scale q from r to 1
            q0=r+a*dt;k1=rhs(v0,v1,v2,q0,s);k2=rhs(*[u+dt/2*k for u,k in zip((v0,v1,v2),k1)],q0+dt/2,s);k3=rhs(*[u+dt/2*k for u,k in zip((v0,v1,v2),k2)],q0+dt/2,s);k4=rhs(*[u+dt*k for u,k in zip((v0,v1,v2),k3)],q0+dt,s)
            v0,v1,v2=[u+dt/6*(a1+2*b+2*c+e) for u,a1,b,c,e in zip((v0,v1,v2),k1,k2,k3,k4)]
        xi=(sub+.5)/Q-.5
        def add(c,V,L):
            h,g,u,R,l=tab[j,c][0];z=V-h-L;a=acc.setdefault((j,c),[[],[],1e300]);a[0].append((V-h).mean());a[1].append((z*z).mean());a[2]=min(a[2],V.min())
        add((),np.array([v0]),0)
        for i in range(K+1):
            I=np.where(binp==i)[0];kk=tab[j,(i,)][1];add((i,),v1[I],kk[0]*xi[I] if i else 0)
            for i2 in range(i,K+1):
                I2=np.where(binp==i2)[0];kk=tab[j,(i,i2)][1];V=v2[np.ix_(I,I2)];L=(kk[0]*xi[I][:,None] if i else 0)+(kk[1]*xi[I2][None,:] if i2 else 0)
                add((i,i2),V,L)
                if os.environ.get('FIT') and it==0 and j>=J-1 and i and i2: print(j,(i,i2),'kappa table',np.round(kk,3),'fit',np.round([12*((V-V.mean())*xi[I][:,None]).mean()/(1-1/Q**2),12*((V-V.mean())*xi[I2][None,:]).mean()/(1-1/Q**2)],3))
bad=0;worst=[-9]*4;tight=[]
for (j,c),(a,b,mi) in sorted(acc.items()):
    h,g,u,R,l=tab[j,c][0];m=np.mean(a);e=np.std(a)/math.sqrt(ns);n=math.sqrt(np.mean(b));en=np.std(b)/math.sqrt(ns)/(2*n+1e-9);tol=2e-3*h/Q
    f=[(-g-m-4*e-tol)/h,(m-u-4*e-tol)/h,(n-R-4*en-tol)/h,(l-mi-tol)/h]
    for q_ in range(4):
        worst[q_]=max(worst[q_],f[q_])
    if os.environ.get('RAT') and j in (0,J//2,J-2,J-1): print(j,c,'norm %.4f R %.4f  gap %.4f g %.4f'%(n,R,-m,g))
    if max(f)>0: bad+=1;print('VIOLATION',j,c,'h %.4f mean %.4f+-%.4f in [-%.4f,%.4f]  norm %.4f<=%.4f  min %.4f>=%.4f'%(h,m,e,g,u,n,R,mi,l)) if bad<12 else 0
    if len(c)<2 and (c==() or c[0] in(1,K//2,K)) and j in(0,J//2):print('j',j,c,'h %.4f  mean-h %.4f+-%.4f in [-%.4f,%.4f]   norm %.4f <= %.4f   min %.4f >= %.4f'%(h,m,e,g,u,n,R,mi,l))
print('lists x times',len(acc),'violations',bad,'largest (value-bound)/h',['%.4g'%w for w in worst])
