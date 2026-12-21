"""Conditioned Wick tables of the squared matrix noise, one row shell at a time."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from coeff import v,vec,here,F,factorial,prod,defaultdict,Counter,json
import numpy as np

def columns():
    group=[[v.K(v.add(a,b)) for b in v.S] for a in v.S]
    data=defaultdict(Counter)
    for t,bucket in v.P.items():
        legs=[(i,j) for i,j in bucket if i<=j]
        linear=t in v.index
        diag=t==v.o
        mat=defaultdict(list)
        for a,h in bucket:
            b=v.inv[h]
            l=v.trunc(-v.e1/v.rate[a]) if diag else 0
            r=v.trunc(v.lin(v.k[a],v.k[b],v.K(t)),v.q(t)) if linear else 0
            row=[]
            for i,j in legs:
                c=v.quad(v.k[a],v.k[b],v.k[i],v.k[j],group[b][i],group[b][j],diag)
                row.append(c*(1+(i!=j)))
                if diag:l-=row[-1]
            mat[v.k[a]].append([l,r]+row)
        labels=[(),(v.index[t],) if linear else ()]+legs
        dual=[tuple(v.inv[i] for i in lab) for lab in labels]
        pairs=[[tuple(sorted(x+y)) for y in dual] for x in labels]
        for k,A in mat.items():
            M=np.array(A,dtype=np.int64)
            assert len(A)*int(abs(M).max())**2<2**63
            out=data[k]
            for row,labs in zip((M.T@M).tolist(),pairs):
                for w,key in zip(row,labs):
                    if w:out[key]+=w
    raw=Counter()
    for a in data.values():raw.update(a)
    assert raw==v.plain()[0]
    return {k:v.heat(row) for k,row in data.items()}

def run():
    C=json.loads((here/'coeff.json').read_text())
    W=columns()
    keys=sorted(W)
    piv=[tuple(x) for x in C['pivots']]
    mult=C['sizes']
    ids=[keys.index(k) for k in v.k]
    for a,i in enumerate(ids):
        k=v.k[a]
        b=vec(a,v.z)
        assert (v.trunc(-v.e1/v.rate[a])-b,v.trunc(v.lin(k,k,0),v.m),b)==piv[i]
    count=len(keys)
    H=[[1],[0,1],[-1,0,1],[0,-3,0,1],[3,0,-6,0,1]]
    P=defaultdict(lambda:[[0]*5 for _ in keys])
    for i,k in enumerate(keys):
        for lab,w in W[k].items():
            u=tuple(j for j in lab if j!=v.z)
            s=P[u][i]
            for j,t in enumerate(H[len(lab)-len(u)]):s[j]+=t*w
        for a,x in enumerate(piv[i]):
            for b,y in enumerate(piv[i]):P[()][i][a+b]-=x*y*mult[i]
    mean=P.pop(())
    assert list(map(sum,zip(*mean)))==C['mean']+[0,0]
    assert all(x[3:]==[0,0] and x[2]>=0 for x in mean)
    actions=Counter()
    for b in range(v.n):
        if b>=v.inv[b]:continue
        s=P.pop((b,v.inv[b]))
        B=[0]*count
        for a,i in enumerate(ids):
            q=2*vec(a,b)
            B[i]+=q
            for d,x in enumerate(piv[i]):s[i][d]-=2*x*q
        assert all(x[3:]==[0,0] for x in s)
        actions[tuple(tuple(x[:3]) for x in s),tuple(B)]+=1
    assert sum(actions.values())==61
    old=Counter((m,tuple(t),tuple(b)) for m,t,b in C['actions'])
    assert old==Counter((m,tuple(map(sum,zip(*t))),b) for (t,b),m in actions.items())
    coeffs=defaultdict(lambda:[0]*4)
    for lab,y in P.items():
        d=len(lab)
        mult0=prod(factorial(j) for j in Counter(lab).values())
        assert d in (3,4)
        s=[(i,x[0],x[1]) for i,x in enumerate(y) if x[0] or x[1]]
        assert all(not any(x[5-d:]) for x in y)
        for i,a,b in s:
            for j,c,e in s:
                if i>j:continue
                u=coeffs[i,j]
                z=mult0*(1+(i!=j))
                if d==3:
                    u[0]+=z*a*c
                    u[1]+=z*(a*e+b*c)
                    u[2]+=z*b*e
                else:u[3]+=z*a*c
    assert list(map(sum,zip(*coeffs.values())))==C['cubics']+[C['fourths']]
    return dict(mean=[x[:3] for x in mean],actions=[[m,t,b] for (t,b),m in sorted(actions.items())],
                high=[[a,b,x[:3],x[3]] for (a,b),x in sorted(coeffs.items())])

if __name__=='__main__':print(json.dumps(run(),separators=(',',':')))
