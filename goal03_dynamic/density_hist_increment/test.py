"""First upper with grouped A tensors. Diagnostic price."""
from pathlib import Path
from collections import defaultdict
from math import factorial as fac,comb,perm
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_history_center'))
from center import M,axes,layer,F
def read(n):
    return json.loads((here.parent/(n+'.json')).read_bytes())
def bins(c,s):
    O=[M.idx[t]for t in axes(c)]
    O=set(O+[122-i for i in O])
    L=F(17 if s==1 else 23,40)
    Z=[[defaultdict(int)for r in range(n+1)]for n in range(4)]
    for k in O:
        for H,a in layer(M.K[k],s,O,'all',L)[()]:
            d=len(H)
            assert d
            for m in range(1<<d):
                h=sum(1024*x+32*y+z for j,(x,y,z)in enumerate(M.K[i]for i in H)if m>>j&1)
                Z[d][m.bit_count()][h]+=M.fact(H)*a*a
    return [[F(max(row.values(),default=0),M.fr**2*fac(d)*comb(d,r))for r,row in enumerate(L)]for d,L in enumerate(Z)]
def advance(B,v):
    y=[F()]*(len(v)+len(B)-1)
    for d,r in enumerate(B):
        for n,x in enumerate(v):
            z=sum(comb(d,a)**2*fac(a)*perm(n,d-a)*r[d-a]for a in range(d+1))
            y[n+d]+=x*M.ur(z)
            for a in range(1,min(n,d)+1):
                m=n+d-2*a
                y[m]+=x*comb(d,a)*M.ur(perm(n,a)*perm(m,d-a)*r[a])
    return y
def pilot(c,s):
    B=bins(c,s)
    tag='plus'if s==1 else'minus'
    a=read('density_history_schmidt/checked')[c][tag]
    v=[M.ur(4*F(a['ranks'][str(j)]))for j in range(7)]
    print(c,s,'L2',sum(float(r[0])*fac(i)for i,r in enumerate(B)))
    for j in range(3,9):
        v=advance(B,v)
        b=sum(y*y for y in v)
        print(2*j,float(b))
if __name__=='__main__':
    for c in 'A':
        for s in (1,-1):pilot(c,s)
