from math import log,sqrt
V=2.3065
v={2:1.25,3:1.391552,4:1.493298,5:1.5707,6:1.6320,7:1.6825,8:1.7245,9:1.760,10:1.790,11:1.817,12:1.842,13:1.863,14:1.883}
for n,a in v.items(): d=V-a; print(n,'n*d %.3f  d/sqrt(log n/n) %.3f  n*d/log n %.3f'%(n*d,d/sqrt(log(n)/n),n*d/log(n)))
