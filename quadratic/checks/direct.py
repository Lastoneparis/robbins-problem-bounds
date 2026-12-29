"""Own direct solution of the modified problem (M1)-(M5), written from the text only: positions on a grid, batches B_j sampled and KNOWN to the player,
E v(0,empty) = mean over the batches.  usage: LOSS K N W rnum D0 T p nq nseq rk seed"""
import sys,itertools,math,numpy as np
LOSS,K,N=map(int,sys.argv[1:4]);W=float(sys.argv[4]);r=int(sys.argv[5])/1024;D0=float(sys.argv[6]);T=float(sys.argv[7]);pw=float(sys.argv[8]);nq,M,rk,seed=map(int,sys.argv[9:13])
be,ga=(3,2) if LOSS else (2,1); rng=np.random.default_rng(seed)
g=[W*r**(K-i) for i in range(K+1)]
pts=[(0,0)]+[(i,a) for i in range(1,K+1) for a in range(nq)]; G=len(pts); ip={p:i for i,p in enumerate(pts)}
xi=lambda p:g[0]/2 if p[0]==0 else g[p[0]-1]+(g[p[0]]-g[p[0]-1])*(p[1]+.5)/nq
# arrivals: fine midpoints; an arrival in bin 0 needs several cost points
arr=[(0,(a+.5)*g[0]/nq,g[0]/nq,0) for a in range(nq)]+[(p[0],xi(p),(g[p[0]]-g[p[0]-1])/nq,ip[p]) for p in pts[1:]]
st=[c for m in range(N+1) for c in itertools.combinations_with_replacement(range(G),m)]; ix={c:i for i,c in enumerate(st)}; S=len(st); m=np.array([len(c) for c in st])
bn=[p[0] for p in pts]
def after(c,y):
    if len(c)<N: return {ix[tuple(sorted(c+(y,)))]:1.}
    top=max(bn[a] for a in c)
    if bn[y]>=top: return {ix[c]:1.}
    o={}; hi=[k for k in range(N) if bn[c[k]]==top]
    for k in hi:
        d=ix[tuple(sorted(c[:k]+c[k+1:]+(y,)))]; o[d]=o.get(d,0)+1/len(hi)
    return o
A=len(arr); TR=np.zeros((S,A,N if N>1 else 1),int); TP=np.zeros(TR.shape); below=np.zeros((S,A,2)) # number charged: average of the two sides at a tie
for i,c in enumerate(st):
    for a,(b,y,w,pt) in enumerate(arr):
        for e,(k,v) in enumerate(after(c,pt).items()): TR[i,a,e]=k; TP[i,a,e]=v
        lo=sum(1 for x in c if bn[x]<b or (bn[x]==b and b>0 and x<pt)); ti=sum(1 for x in c if b>0 and x==pt); below[i,a]=(lo,ti)
ya=np.array([a[1] for a in arr]); wa=np.array([a[2] for a in arr])
cost=lambda s,n,z:(s*n+z)**2-s*(s-1)*n+z+be*(s*n+z)+ga
J=math.ceil(T/-math.log(r)); sj=lambda j:max(1.,((r**-(j+1)-1)/D0)**pw)
s=sj(J); v=np.zeros((S,M))
for i,c in enumerate(st):
    u=sorted(g[bn[x]] for x in c); v[i]=min(ga+(1+be)*s*sum(math.exp(-w) for w in u)+2*s*s*sum(k*math.exp(-w) for k,w in enumerate(u)),cost(s,len(c),W))
sh=[0 if b<=1 else ip[(b-1,a)] for b,a in pts]; top=[ip[(K,a)] for a in range(nq)]
def rhs(v,q,s):
    out=-W*v; 
    for a in range(A):
        cont=(TP[:,a,:,None]*v[TR[:,a,:]]).sum(1)/s+(1-1/s)*v; z=q*ya[a]; lo,ti=below[:,a,0],below[:,a,1]; acc=0
        for k in range(N+1):                         # ties: number below uniform binomial(ti,1/2)
            pr=np.array([math.comb(int(t),k)/2**int(t) if k<=t else 0 for t in ti]); 
            if pr.any(): acc=acc+pr[:,None]*np.minimum(cost(s,lo+k,z)[:,None],cont)
        out+=wa[a]*acc
    return out
for j in range(J-1,-1,-1):
    s1,s=s,sj(j); De=r**-(j+1)-1
    if s1>s:                                         # thinning
        rr=s/s1; nv=np.zeros_like(v)
        for i,c in enumerate(st):
            for keep in itertools.product((0,1),repeat=len(c)): nv[i]+=np.prod([rr if k else 1-rr for k in keep])*v[ix[tuple(x for x,k in zip(c,keep) if k)]]
        v=nv
    nu=rng.poisson(De*(g[K]-g[K-1]),M); cn=np.array([rng.multinomial(n,[1/nq]*nq) for n in nu]).T.astype(float)   # batch, known
    nv=np.zeros_like(v); pk=1/s; P0=(1-pk)**nu; P1=nu*pk*(1-pk)**np.maximum(nu-1,0)
    for i,c in enumerate(st):
        d=tuple(sorted(sh[x] for x in c)); room=N-len(c); one=lambda:sum(cn[a]*v[ix[tuple(sorted(d+(top[a],)))]] for a in range(nq))/np.maximum(nu,1)
        if room==0: nv[i]=v[ix[d]]
        elif room==1: nv[i]=P0*v[ix[d]]+(1-P0)*one()
        else:
            two=sum((cn[a]*(cn[a]-1)/2 if a==b else cn[a]*cn[b])*v[ix[tuple(sorted(d+(top[a],top[b])))]] for a in range(nq) for b in range(a,nq))/np.maximum(nu*(nu-1)/2,1)
            nv[i]=P0*v[ix[d]]+P1*one()+(1-P0-P1)*two
    v=np.minimum(nv,cost(s,m,r*W)[:,None]); d=(1-r)/rk
    for k in range(rk):
        q=r+k*d; k1=rhs(v,q,s);k2=rhs(v+d/2*k1,q+d/2,s);k3=rhs(v+d/2*k2,q+d/2,s);k4=rhs(v+d*k3,q+d,s); v=v+d/6*(k1+2*k2+2*k3+k4)
print(f"direct nq={nq}: E v(0) = {v[0].mean():.5f} +- {v[0].std()/M**.5:.5f}   E over the batches; sd {v[0].std():.4f}")
