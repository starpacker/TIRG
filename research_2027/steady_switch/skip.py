"""Feasible phase paths with stalls, boundary ambiguity and skipped sectors."""
import numpy as np
from seal import P,dump
import pandas as pd
from band import EDGE

def masks(e):
    a=[0,0]
    for j,(l,u) in enumerate(zip(EDGE,[360,450,560,1000])):
        for x in range(l-e,u+e+1):
            a[1-j%2]|=1<<(x%1000)
    return a
def possible(bits,m,h=127,l=0):
    assert h>=l>=0
    state=m[bits[0]]
    shifts=[]
    r=h-l
    t=1
    while r>0:
        i=min(t,r)
        shifts.append(i)
        r-=i
        t+=i
    full=(1<<1000)-1
    for b in bits[1:]:
        x=state<<l
        for j in shifts:x|=x<<j
        state=((x&full)|(x>>1000))&m[b]
        if not state:return False
    return True

def verify():
    rng=np.random.default_rng(414)
    m=masks(2)
    allowed=[np.array([bool(v>>i&1) for i in range(1000)]) for v in m]
    for _ in range(60):
        h=int(rng.integers(10,400))
        l=int(rng.integers(0,h))
        b=rng.integers(2,size=18).tolist()
        a=allowed[b[0]]
        for bit in b[1:]:
            z=np.r_[0,np.cumsum(np.r_[a,a])]
            j=1000+np.arange(1000)
            a=allowed[bit]&(z[j-l+1]>z[j-h])
        assert bool(a.any())==possible(b,m,h,l)
    print('60 bitset versus dense reachability tests passed')

def main():
    z=pd.read_csv(P/'field_scores.csv')
    B=np.unpackbits(np.load(P/'field/input.npy')[:,0],axis=1)
    out={}
    for l,h,e in [(0,110,2),(5,110,2),(5,127,2),(5,180,2),(1,110,2),(4,110,2),(5,110,10)]:
        m=masks(e)
        pos=neg=0
        for row in z[z.group=='ON'].itertuples():
            bits=B[row.id,::int(row.coin)].tolist()
            pos+=possible(bits,m,h,l)
            neg+=possible(bits[::-1],m,h,l)
        out[f'l{l}_h{h}_e{e}']=dict(forward=pos,reverse=neg)
    dump('skip.json',out)
if __name__=='__main__':
    verify()
    main()
