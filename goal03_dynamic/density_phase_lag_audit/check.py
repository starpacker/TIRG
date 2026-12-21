"""Full integer audit without using transfer.marked, simplex, shift.c or the lag solver."""
from pathlib import Path
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from itertools import combinations
from fractions import Fraction as F
from collections import Counter
from math import factorial as fac
from functools import cache
import hashlib,json
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import lift as c
a,b,d=[c.id0[k] for k in ((1,0,0),(1,2,0),(-1,-1,0))]
X=bytes([b]);Y=bytes([a,d,d])
unit=1<<58;rate=1<<52
alpha=c.rate(X);beta=c.rate(Y)
gap=F(beta-alpha,500)
assert gap>0
@cache
def exponential(n):
    x=F(-n,125000)
    lo=sum(x**j/fac(j)for j in range(42))
    return lo,lo+x**42/fac(42)
@cache
def transition(x,y):
    if x==y:return tuple(u/250 for u in exponential(x))
    if x>y:return transition(y,x)
    return tuple((exponential(x)[i]-exponential(y)[1-i])*F(500,y-x)for i in range(2))
K=transition(alpha,beta)
@cache
def node(x):
    # Convolution of K with e^{-xs}; x is 500 times the continuous rate.
    p=transition(alpha,x);q=transition(beta,x)
    low,high=[(p[i]-q[1-i])*500000*rate/(gap*K[1-i]) for i in range(2)]
    assert 0<low<=high<1100*rate and round(low)==round(high)
    return round(low)
def endpoint(W):
    out=Counter()
    for i,x in enumerate(W):
        R=W[:i]+W[i+1:]
        for l in range(len(R)+1):
            for J in combinations(range(len(R)),l):
                A=c.without(R,J); C=bytes(R[j]for j in J)
                for r in range(4-l):
                    for U,V in c.vertex(x,C,r):
                        out[bytes(sorted(A+U))]+=V
    legs=[(H,round(F(v*unit,c.B)),node(c.rate(H))) for H,v in out.items() if v]
    assert all(0<abs(x)<5*unit for _,x,_ in legs)
    return legs
def div(x,y):
    return x//y if x>=0 else -((-x)//y)
def code(h):
    w=0
    for t in c.canon(h):w=128*w+t
    return (len(h)<<56)+w
@cache
def options(L):
    # All submultisets of the LEFT word which could be removed. A repeated
    # left leg must be counted once for each possible set of labelled slots.
    out=[]
    for n in range(1,len(L)+1):
        for sub in combinations(range(len(L)),n):
            H=bytes(L[k] for k in sub)
            out.append((c.without(L,sub),H,bytes(122-i for i in H),c.rate(H)))
    return out
def calc():
    P,Q=endpoint(X),endpoint(Y)
    result=Counter()
    emitted=0
    frequencies={c.rate(H) for H,_,_ in P+Q}
    assert len(frequencies)==len(set(node(v) for v in frequencies))
    per=(F(7*1100+4,unit)+F(50,rate))*F(beta,250)+F(1,unit)
    assert per<F(5,10**12)
    assert max(25*unit**2,25*unit*1100*rate,
               25*1100*unit*beta,25*1100*unit*108*2400000)<2**127
    assert max(F(fac(n))/F(1487,500)**n for n in range(9))<9
    def pairs():
        for left,x,u in P:
            yield left,Y,div(x*u,rate),beta
        for right,y,v in Q:
            yield X,right,div(y*v,rate),-alpha
        for left,x,u in P:
            for right,y,v in Q:
                if u!=v:yield left,right,div(div(x*y,unit)*(v-u),rate),0
    for L,R,w,r in pairs():
        assert w
        x=div(w*r,250)if r else w
        assert x
        if x:
            result[code(L+R)]+=x
            emitted+=1
        for A,C,D,q in options(L):
            if D[0] not in R:continue
            B=R;mult=1
            for sel in D:
                choices=B.count(sel)
                if not choices:break
                mult*=choices
                B=B.replace(bytes([sel]),b'',1)
            else:
                x=w
                for j in C:
                    x=div(x*500,c.q[j])
                    assert x
                if r:x=div(x*(r+q if r<0 else r-q),250)
                assert x or abs(r)==q
                if x:
                    result[code(A+B)]+=mult*x
                    emitted+=mult
    assert emitted<2400000
    return {k:v for k,v in result.items()if v},dict(F=len(P),G=len(Q),terms=emitted)
def check(path):
    result,stats=calc()
    with np.load(path/'lag.npz') as data:
        keys=data['keys']
        rows=data['grid']
    assert rows.dtype==np.int64 and rows.shape==(len(keys),2)
    assert len(keys)==len(result) and np.all(keys[1:]>keys[:-1])
    hist=Counter()
    for k,row in zip(keys,rows):
        key=int(k)
        x=result[key]
        assert x==int.from_bytes(row.tobytes(),'little',signed=True)
        hist[key>>56]+=1
    tag=hashlib.sha256(keys.tobytes()+rows.tobytes()).hexdigest()
    ref=json.loads((here.parent/'density_phase_lag'/'low.json').read_bytes())
    assert tag==ref['grid_hash'] and stats['terms']==ref['raw_terms']
    return dict(**stats,rates=node.cache_info().currsize,coefs=len(result),hist={str(i):v for i,v in hist.items()},digest=tag)
if __name__=='__main__':
    assert __debug__ and sys.byteorder=='little'
    z=check(Path(sys.argv[1]))
    print(json.dumps(z,indent=1))
    f=here/'checked.json'
    if f.exists():assert z==json.loads(f.read_bytes())
