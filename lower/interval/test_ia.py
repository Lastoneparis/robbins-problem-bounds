import subprocess, mpmath as mp
mp.mp.prec=200; f=float.fromhex; w=[0]*9; bad=0; n=0
assert abs(mp.mpf(6.93147180369123816490e-01)+mp.mpf(1.90821492927058770002e-10)-mp.log(2))<mp.mpf(2)**-85
assert abs(mp.mpf(1.57079632673412561417e+00)+mp.mpf(6.07710050650619224932e-11)-mp.pi/2)<mp.mpf(2)**-86
for l in subprocess.run(['./test_ia'],capture_output=True,text=True).stdout.splitlines():
    t=[mp.mpf(f(a)) for a in l.split()]; x,y,z=t[:3]; n+=1
    for i,v in enumerate([mp.exp(x),mp.sin(y),mp.cos(y),mp.log(z),mp.sqrt(z),mp.asinh(z),x/z,x*y,x-y]):
        lo,hi=t[3+2*i],t[4+2*i]
        if not lo<=v<=hi: bad+=1; print('BAD',i,x,y,z,lo,hi)
        w[i]=max(w[i],float((hi-lo)/max(abs(v),mp.mpf(10)**-300)) if i not in(1,2,3) else float(hi-lo))
print(n,'points, violations',bad); print('max width (relative; absolute for sin, cos, log):',['%.1e'%a for a in w])
