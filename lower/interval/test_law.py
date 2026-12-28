import subprocess
from mpmath import mp, mpf, exp
mp.dps=40
for l in subprocess.run(['./test_law'],capture_output=True,text=True).stdout.splitlines():
    a,b,m,s,v,v2=[mpf(x) for x in l.split()]; pa=[exp(-a)]; pb=[exp(-b)]
    for k in range(1,220): pa.append(pa[-1]*a/k); pb.append(pb[-1]*b/k)
    e=e2=mpf(0)
    for i,p in enumerate(pa):
        for j,q in enumerate(pb):
            x=m+(-7*(i-a)+19*(j-b))/32
            if s==1: x=-x
            if x>0: e+=p*q*x; 
            if x>0: e2+=p*q*x*x
    print('side',int(s),'E',mp.nstr(e,12),'bound-exact %s, second moment %s'%(mp.nstr(v-e,3),mp.nstr(v2-e2,3)),'ok' if v>=e and v2>=e2 else 'VIOLATION')
