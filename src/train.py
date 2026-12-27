"""Fit D(state) = Y - V_policy(state) by regression on pathwise targets, then a small student giving c = D(state) and
q(z) = D(state + atom z) - D(state) at the nodes ZQ.   usage: train.py tag out.net [h1 h2 epochsT epochsS]"""
import os, sys, glob, numpy as np, torch, torch.nn as nn, time
tag, out = sys.argv[1:3]; h1, h2, eT, eS = (int(x) for x in (sys.argv[3:7] or (64, 64, 12, 12)))
NF, NQ = 58, 16; TAUMAX = 4.8
ZQ = np.array([0.0,0.4,0.8,1.2,1.6,2.0,2.5,3.0,3.6,4.4,5.5,7.0,9.0,12.0,15.5,20.0], 'f4')
files = [f for t in tag.split(',') for f in sorted(glob.glob(f'data/{t}.*.bin'))]; R = 2*NF+2
ns = [os.path.getsize(f)//(4*R) for f in files]; N = sum(ns); print(N, flush=True); rng = np.random.default_rng(1); torch.manual_seed(1)
X = np.empty((N, NF), 'f4'); Xz = np.empty((N, NF), 'f4'); t = np.empty(N, 'f4'); z = np.empty(N, 'f4'); perm = rng.permutation(N); o = 0
for f, k in zip(files, ns):
    B = np.fromfile(f, 'f4').reshape(-1, R); i = perm[o:o+k]; o += k; X[i] = B[:, :NF]; Xz[i] = B[:, NF+2:]; t[i] = B[:, NF]; z[i] = B[:, NF+1]
del B; w = torch.tensor((np.expm1(X[:, 2]) + 20.)**-.75); w /= w.mean()
mean = X[:1000000].mean(0); sd = X[:1000000].std(0) + 1e-3
for B in (X, Xz):
    for i in range(0, N, 100000): B[i:i+100000] = np.clip((B[i:i+100000]-mean)/sd, -6, 6)
dev = 'mps'; X, Xz, z = map(torch.from_numpy, (X, Xz, z)); t = torch.from_numpy(np.clip(t, -1, 2))
nv = 200000; n = len(X)
class Act(nn.Module):
    def forward(s, x): return .5*(x + torch.sqrt(x*x + 1))
def mlp(*h): 
    L = []
    for a, b in zip(h[:-1], h[1:]): L += [nn.Linear(a, b), Act()]
    return nn.Sequential(*L[:-1])
def run(net, loss, ep, lr, bs=8192):
    net.to(dev); opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-4); steps = ep*((n-nv)//bs)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, lr, total_steps=steps+1, pct_start=.1); t0 = time.time()
    for e in range(ep):
        p = torch.randperm(n-nv) + nv
        for i in range((n-nv)//bs):
            l = loss(net, p[i*bs:(i+1)*bs]); opt.zero_grad(); l.backward(); nn.utils.clip_grad_norm_(net.parameters(), 1.); opt.step(); sch.step()
        with torch.no_grad(): v = np.mean([loss(net, torch.arange(j, j+20000)).item() for j in range(0, nv, 20000)])
        print(f'ep {e} val {v:.6f} rmse {v**.5:.5f} {time.time()-t0:.0f}s', flush=True)
T = mlp(NF, 256, 256, 256, 1)
def lT(net, i): return (w[i].to(dev)*(net(X[i].to(dev))[:, 0] - t[i].to(dev))**2).mean()
vt = (w[:nv]*t[:nv]).sum()/w[:nv].sum(); print('const rmse', ((w[:nv]*(t[:nv]-vt)**2).mean())**.5)
run(T, lT, eT, 2e-3); T.eval()
with torch.no_grad():
    DT = torch.cat([T(X[i:i+65536].to(dev))[:, 0].cpu() for i in range(0, n, 65536)])
    DZ = torch.cat([T(Xz[i:i+65536].to(dev))[:, 0].cpu() for i in range(0, n, 65536)])
zq = torch.tensor(ZQ); m = torch.clamp(torch.searchsorted(zq, z, right=True)-1, 0, NQ-2); fr = (z-zq[m])/(zq[m+1]-zq[m])
print('D sd', DT.std().item(), 'q sd', (DZ-DT).std().item())
S = mlp(NF, h1, h2, 1+NQ)
def lS(net, i):
    o = net(X[i].to(dev)); mi = m[i].to(dev)[:, None]; f = fr[i].to(dev); W = w[i].to(dev)
    q = (1-f)*o[:, 1:].gather(1, mi)[:, 0] + f*o[:, 1:].gather(1, mi+1)[:, 0]; d = DT[i].to(dev)
    return (W*((o[:, 0]-d)**2 + (q-(DZ[i].to(dev)-d))**2)).mean()
run(S, lS, eS, 4e-3)
S.cpu(); Ls = [l for l in S if isinstance(l, nn.Linear)]
with open(out, 'wb') as f:
    np.array([NF, h1, h2, 1+NQ], 'i4').tofile(f); np.array([TAUMAX], 'f4').tofile(f); mean.astype('f4').tofile(f); (1/sd).astype('f4').tofile(f)
    for l in Ls: l.weight.detach().numpy().T.astype('f4').copy(order='C').tofile(f); l.bias.detach().numpy().astype('f4').tofile(f)
torch.save({'T': T.cpu().state_dict(), 'mean': mean, 'sd': sd}, out + '.teacher.pt')
