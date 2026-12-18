"""Small vector-valued signs with exactly the full visible Wick projection."""
from gauge_match import *
from hashlib import sha256
import numpy as np
from random import Random
def classes(keep):
    hh=sorted({rep(k) for k in modes if high(k)})
    selected=[hh[i] for i in bits(keep)]
    labels=[rep(k) for k in modes if k==rep(k) and k not in selected]
    def actor(k):
        u=rep(k)
        if u in selected:return sum(1<<labels.index(t) for t in labels_legs(u))
        return 1<<labels.index(u)
    d={k:(actor(k),1<<selected.index(rep(k)) if rep(k) in selected else 0) for k in modes}
    pair={}
    for a,b in product(modes,repeat=2):
        p=tuple(a[i]+b[i] for i in range(3))
        i,j=d[a];u,v=d[b]
        pair.setdefault(p,[]).append((i^u,j^v))
    rows=[Counter() for j in range(2)]
    for p,components in pair.items():
        s=tuple(-j for j in p)
        for u,v in components:
            if s in d and v!=d[s][1]:rows[0][u^d[s][0]]+=1
            for k,l in pair[s]:
                if l!=v:rows[1][u^k]+=1
    print('selected, nonhigh vertices',len(selected),len(labels))
    for row in rows:
        print('ordered total, survive full group, nonzero characters, digest',sum(row.values()),row[0],len(row)-1,
              sha256(str(sorted(row.items())).encode()).hexdigest()[:24])
    assert rows[0][0]==12*len(selected)
    return labels,rows
labels_legs=labels
def color(rows,n,d,restart=10,limit=3000):
    edges=sorted(set(rows[0]+rows[1])-{0})
    m=len(edges)
    target=1<<d
    mat=np.array([[(z>>j)&1 for j in range(n)] for z in edges],dtype=np.uint8)
    fibers=[np.flatnonzero(mat[:,j]) for j in range(n)]
    vars=[np.flatnonzero(row) for row in mat]
    order=sorted(range(n),key=lambda j:-len(fibers[j]))
    rng=Random(137+n*1024+17*d)
    best=m+1
    for trial in range(restart):
        x=np.array([rng.randrange(target) for j in range(n)],dtype=np.uint8)
        z=np.bitwise_xor.reduce(mat*x,axis=1)
        for i in range(limit):
            bad=np.flatnonzero(z==0)
            if len(bad)<best:best=len(bad)
            if not len(bad):
                assert all(xor_bits(int(x[j]) for j in range(n) if s>>j&1) for s in edges)
                print('bits, labels, edges, trial, iterations',d,target,m,trial,i)
                print('encoding',*x.tolist())
                return x.tolist()
            if i%12==11:
                j=int(rng.choice(vars[rng.choice(bad)]))
                dx=rng.randrange(1,target)
            else:
                winners=[]
                value=m
                for j in vars[rng.choice(bad)]:
                    c=np.bincount(z[fibers[j]],minlength=target)
                    v=int(c[1:].min())-int(c[0])
                    if v>value:continue
                    if v<value:winners.clear();value=v
                    winners.append((int(j),c))
                j,c=rng.choice(winners)
                dx=int(rng.choice(np.flatnonzero(c[1:]==c[1:].min())))+1
            x[j]^=dx
            z[fibers[j]]^=dx
    print('inconclusive bits, edges, min uneliminated',d,m,best)
def main():
    hh=sorted({rep(k) for k in modes if high(k)})
    for s in [4095,sum(1<<hh.index(k) for k in ((0,1,2),(0,2,-1),(2,-1,0)))]:
        labels,rows=classes(s)
        for d in ((7,6,5) if s==4095 else (4,3)):
            color(rows,len(labels),d,restart=6,limit=4000 if d==6 else 900)
if __name__=='__main__':
    assert __debug__
    main()
