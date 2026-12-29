"""Exact two-sided bounds L <= V_n <= U for n uniform observations seen only through M equal cells.
L: loss c(1+#others in strictly lower cells);  U: loss c(1+#others in the same or lower cells).  Rational arithmetic."""
import sys
from fractions import Fraction as F
from functools import lru_cache
from math import comb
LOSS={'r':lambda r:r,'r2':lambda r:r*r,'r(r+1)':lambda r:r*(r+1)}
def bounds(n,M,c):
    def ex(j,k,num):                       # E c(1+j+Bin(k,num/M))
        return sum(F(comb(k,i)*num**i*(M-num)**(k-i),M**k)*c(1+j+i) for i in range(k+1))
    ex=lru_cache(None)(ex); out=[]
    for up in (0,1):
        @lru_cache(None)
        def v(s,k):                        # s: sorted cells of the past, k: observations to come (k>=1)
            t=F(0)
            for a in range(M):
                j=sum(1 for x in s if (x<=a if up else x<a))
                acc=ex(j,k-1,a+up)
                t+=acc if k==1 else min(acc,v(tuple(sorted(s+(a,))),k-1))
            return t/M
        out.append(v((),n))
    return out
if __name__=='__main__':
    name=sys.argv[1];n=int(sys.argv[2])
    for M in map(int,sys.argv[3:]):
        l,u=bounds(n,M,LOSS[name]);c=LOSS[name]
        print(name,'n',n,'M',M,'L %.6f U %.6f  U-L %.6f  bound %.4f'%(l,u,u-l,c(n)*n*(n-1)/(2*M)),'ok' if u-l<=F(c(n)*n*(n-1),2*M) else 'VIOLATION')
