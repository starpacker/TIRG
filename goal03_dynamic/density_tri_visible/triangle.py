"""The two visible quadratic-current products as exact cubic orbit words."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import cache
from itertools import product, combinations_with_replacement
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as z
axes=[(1,0,0),(1,1,0),(2,1,0)]
O={z.id0[k] for k in axes}
O|={122-i for i in O}
Q=[F(x,500)for x in z.q]
def pairs(i):
    for j in range(123):
        k=z.ix.get(z.w[i]-z.w[j],-1)
        if k<j:continue
        w=((Q[j]-Q[i])*Q[j]+(Q[k]-Q[i])*Q[k])/(50*(Q[i]+Q[j]+Q[k]))
        if w:yield j,k,w*(1 if j==k else 2)
@cache
def wick(H):
    # Recursive Wick expansion by either retaining the first slot or pairing it.
    if not H:return {b'':F(1)}
    i=H[0];L=H[1:]
    A=Counter({H[:1]+K:v for K,v in wick(L).items()})
    n=L.count(122-i)
    if n:
        for K,v in wick(L.replace(bytes([122-i]),b'',1)).items():A[K]+=n*v/Q[i]
    return A
def labels():
    out=Counter();square=Counter()
    for i in O:
        v=[(j,k,x)for j,k,x in pairs(i)if j in O and k in O]
        assert len(v)==1
        a,b,x=v[0]
        for j,k,y in pairs(122-i):
            visible=j in O and k in O
            for L,w in wick(bytes(sorted((a,b,j,k)))).items():
                H=z.canon(L)
                if visible:square[H]+=w*x*y
                out[H]+=w*x*y*(1 if visible else 2)
    return dict(P=out,J2=square)
if __name__=='__main__':
    for name,S in labels().items():
        print(name,len(S),float(S[b'']),Counter(map(len,S)))
