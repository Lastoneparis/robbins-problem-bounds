import re
src=open('curve.py').read().split("C={")[0];exec(src)
te=np.array([0,.1,.2,.35,.5,.75,1,1.4,1.9,2.5,3.5,5]);b=np.array([2.209,2.316,2.414,2.546,2.659,2.804,2.916,3.023]+[3.078]*4)
B=lambda be,s:np.interp(s,te,b)
o=[loss(b,12,h,4,1,2) for h in(.04,.02,.01)];print('same curve, cut at 12',o,(4*o[2]-o[1])/3)
