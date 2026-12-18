"""Quartet-dependent AM-GM certificate on the real Fourier orbit.
No reduction of the optimized field to its shell means.
"""
from itertools import product,permutations
from collections import Counter
from pathlib import Path
from math import prod
from fractions import Fraction as F
def dot(x):return sum(i*i for i in x)
def neg(x):return tuple(-i for i in x)
def rep(x):return max(x,neg(x))
def shell(x):return tuple(sorted(map(abs,x)))
W=[t for t in product(range(-3,4),repeat=3) if dot(t)<=9]
S=sorted(set(shell(v) for v in W))
V=sorted(set(rep(v) for v in W))
sid=[S.index(shell(v)) for v in V]
id0={v:V.index(rep(v)) for v in W}
def rot(x,p,e):
    return tuple(x[i]*s for i,s in zip(p,e))
G=[[id0[rot(x,p,e)] for x in V] for p in permutations(range(3)) for e in product((-1,1),repeat=3) if e[0]==1]
def canon(k):
    return min(tuple(sorted(r[j] for j in k)) for r in G)
def pairs(k):
    a,b,c,d=k
    return [tuple(sorted((canon((a,i)),canon((j,l))))) for i,j,l in ((b,c,d),(c,b,d),(d,b,c))]
def make():
    assert len(V)==62 and len(W)==123 and len(S)==10
    p=Counter(canon((id0[x],id0[y])) for x in W for y in W)
    ser={}
    for a,b in product(W,repeat=2):
        t=(a[0]+b[0],a[1]+b[1],a[2]+b[2])
        ser.setdefault(t,[]).append((id0[a],id0[b]))
    z=Counter()
    for u,terms in ser.items():
        for t in terms:
            for s in ser[neg(u)]:z[tuple(sorted(t+s))]+=1
    q=Counter()
    for key,n in z.items():q[canon(key)]+=n
    assert sum(p.values())==123**2 and len(p)>60
    return dict(sorted(p.items())),dict(sorted(q.items()))
def optimize(P,E):
    import numpy as np
    import scipy.optimize as opt
    from scipy.sparse import coo_matrix
    a=np.array([sid[i] for i in range(len(V))])
    b=np.array(list(E));s=a[b]
    w=np.array(list(E.values()),float)
    n=np.array([sum(shell(x)==k for x in W) for k in S])
    x=np.ones(len(n))/len(W)**.5
    for _ in range(90):
        g=np.bincount(s.ravel(),weights=(np.prod(x[s],axis=1)[:,None]*w[:,None]/x[s]).ravel())/n
        x=g/np.sqrt(np.dot(n,g*g))
    v=x[a]
    print('orbits and multiplicities',S,n)
    print('candidate',x,'objective',float(w@np.prod(x[s],axis=1)))
    pick=sorted({(e,j) for e in E for j in pairs(e)})
    index={u:i for i,u in enumerate(P)}
    edges={e:i for i,e in enumerate(E)}
    entry=len(P)
    num=len(pick)
    rows=[];cols=[];data=[]
    for k,(e,j) in enumerate(pick):
        rows.append(entry+edges[e]);cols.append(k);data.append(1.)
        for z in j:
            rows.append(index[z]);cols.append(k)
            data.append(E[e]*np.prod(v[list(e)])/(2*P[z]*np.prod(v[list(z)])**2))
    for i in range(entry):rows.append(i);cols.append(num);data.append(-1)
    mat=coo_matrix((data,(rows,cols)),shape=(entry+len(E),num+1)).tocsc()
    y=opt.linprog(np.r_[np.zeros(num),1.],mat[:entry,:],np.zeros(entry),mat[entry:,:],np.ones(len(E)),method='highs-ds',
        options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    print('variables',num,'optimum',y.fun,'message',y.message)
    if not y.success:return
    r=[j for j,(i,k) in enumerate(P) if i!=k]+list(range(entry,entry+len(E)))
    mat0=mat[r,:-1]
    goal=np.r_[np.full(entry,y.fun),np.ones(len(E))][r]
    one=mat0@np.ones(num)
    from scipy.sparse import hstack
    y=opt.linprog(np.r_[np.zeros(num),-1.],A_eq=hstack((mat0,one[:,None])),
                    b_eq=goal,method='highs-ds',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    assert y.success
    print('interior radius',y.x[-1])
    return x,{key:v+y.x[-1] for key,v in zip(pick,y.x[:-1])}
if __name__=='__main__':
    P,E=make()
    print('quartets',len(E),sum(E.values()),'pairs',len(P),flush=True)
    optimize(P,E)
