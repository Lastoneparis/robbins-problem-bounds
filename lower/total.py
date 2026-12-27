# assembles the bound from the logs: V >= 7/3 - sum
import re
v=lambda f: float(re.search(r'8 parts upper ([\d.]+)',open(f).read())[1])
import os
kc='Kcf.log' if os.path.getsize('Kcf.log') else 'Kc6.log'
t={'R1 (case a, Xi)':v('R1f.log'),'K1 (kept, margin)':v('K1f.log'),'R2+K2p+e^cD3p':0.0006076798253036789+0.0001210741,'Rc (case a, ramps)':v('Rcf.log'),'Kc (kept, guard, ramps)':v(kc),'R2~+K2*+D3':1.7247201968547544e-05+0.002184921}
for k,x in t.items(): print('%-26s %.7f'%(k,x))
print('sum %.7f   V >= %.6f'%(sum(t.values()),7/3-sum(t.values())), kc)
