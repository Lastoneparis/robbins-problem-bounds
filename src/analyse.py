"""Collect the chunks of the final run, certify, and write run/batches.csv, run/result.json, paper/numbers.tex.
usage: analyse.py DIR_WITH_CHUNKS plan.json REPO"""
import sys, glob, json, csv, hashlib, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from certify_rich import certify
d, planf, repo = sys.argv[1:4]; plan = json.load(open(planf)); files = sorted(glob.glob(d + '/chunk*.txt'), key=lambda f: int(''.join(ch for ch in os.path.basename(f) if ch.isdigit())))
assert len(files) == plan['chunks'], f"{len(files)} chunks of {plan['chunks']}: not complete, bounds not computed"
hdr = None; rows = []; psimax = 0
for k, f in enumerate(files):
    done = False
    for l in open(f):
        if l.startswith('# B '): hdr = l.split()[2:]
        elif l.startswith('B '): rows.append(dict(zip(hdr, l.split()[1:]), chunk=k))
        elif l.startswith('Psimax'): psimax = max(psimax, float(l.split()[1]))
        elif l.startswith('TOTAL'): done = True
        elif l.startswith('# robbins'): assert f"seed={plan['seed']} first={k*plan['chunk_size']} n={plan['chunk_size']} " in l, l
    assert done, f
with open(repo + '/run/batches.csv', 'w', newline='') as fo:
    w = csv.DictWriter(fo, ['chunk'] + hdr); w.writeheader(); w.writerows(rows)
c = certify(rows, plan); g = lambda k: np.array([float(r[k]) for r in rows]); n = g('n').sum(); assert n == plan['n']
ml, mu = g('sumSm').sum()/n, g('sumSp').sum()/n; vl, vu = g('sumSm2').sum()/n - ml*ml, g('sumSp2').sum()/n - mu*mu; cov = g('sumSmSp').sum()/n - ml*mu
bl, bu = g('sumSm')/g('n'), g('sumSp')/g('n')
res = dict(c, sd_lower=vl**.5, sd_upper=vu**.5, gap=mu-ml, sd_gap=(vl+vu-2*cov)**.5, se_gap=((vl+vu-2*cov)/n)**.5, se_lower_batches=bl.std(ddof=1)/len(bl)**.5, se_upper_batches=bu.std(ddof=1)/len(bu)**.5,
  mean_M_at_stop=g('sumM').sum()/n, se_M=(g('sumM2').sum())**.5/n, mean_T=g('sumT').sum()/n, mean_rho=g('sumRho').sum()/n, events=g('sumEv').sum()/n, forced=int(g('nforced').sum()), fallback=int(g('nfallback').sum()),
  hitM=int(g('nhitM').sum()), hitPsi=int(g('nhitPsi').sum()), guards=int(g('nguard').sum()), nviol=int(g('nviol').sum()), far_binding=int(g('nfarbind').sum()), psimax=psimax, max_lower=g('maxSm').max(), min_upper=g('minSp').min())
json.dump(res, open(repo + '/run/result.json', 'w'), indent=1)
def sci(x): m, e = f'{x:.1e}'.split('e'); return rf'{m}\times10^{{{int(e)}}}'
N = dict(rLo=f"{np.floor(c['lower_bound']*1e6)/1e6:.6f}", rUp=f"{np.ceil(c['upper_bound']*1e6)/1e6:.6f}", rLox=f"{c['lower_bound']:.7f}", rUpx=f"{c['upper_bound']:.7f}", rW=sci(c['upper_bound']-c['lower_bound']),
  rmLo=f'{ml:.7f}', rmUp=f'{mu:.7f}', rsLo=f'{vl**.5:.4f}', rsUp=f'{vu**.5:.4f}', rseLo=sci((vl/n)**.5), rseUp=sci((vu/n)**.5), rgap=sci(mu-ml), rsegap=sci(res['se_gap']), rsdgap=f"{res['sd_gap']:.4f}",
  rpLo=sci(ml-c['lower_bound']), rpUp=sci(c['upper_bound']-mu), rforced=f"{res['forced']:,}".replace(',', r'\,'), rfallback=f"{res['fallback']:,}".replace(',', r'\,'), rguard=f"{res['guards']:,}".replace(',', r'\,'), rviol=str(res['nviol']),
  rM=f"{res['mean_M_at_stop']:+.5f}", rseM=f"{res['se_M']:.5f}", rT=f"{res['mean_T']:.2f}", rrho=f"{res['mean_rho']:.2f}", rev=f"{res['events']:.0f}", rminLo=f"{c['min_lower_score']:.2f}", rmaxUp=f"{c['max_upper_score']:.2f}", rpsimax=f'{psimax:.2f}', rhitPsi=str(res['hitPsi']),
  rratMeng=f"{(2.306646-2.305939)/(c['upper_bound']-c['lower_bound']):.1f}", rratOld=f"{(2.3066143-2.3061638)/(c['upper_bound']-c['lower_bound']):.1f}")
open(repo + '/paper/numbers.tex', 'w').write(''.join(f'\\newcommand{{\\{k}}}{{{v}}}\n' for k, v in N.items()))
for k, v in res.items(): print(k, v)
