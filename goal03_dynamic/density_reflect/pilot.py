"""Signed OU marker screening only. Raw, free-adjoint and reflected sources."""
from pathlib import Path
import sys,json
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_lag_sum'))
from account import *
from math import fsum
from functools import lru_cache
@cache
def canonical(i,H):
    j,h=min((int(row[i]),tuple(sorted(int(row[b])for b in H)))for row in sym)
    return j,h
@cache
def orb(i,H):
    return len({(int(row[i]),tuple(sorted(int(row[b])for b in H)))for row in sym})
def vector():
    inp=json.loads((here/'signed3.json').read_bytes())
    S=Counter()
    for i in f.root:
        for h,v in inp[f.abc[i]].items():
            H=tuple(bytes.fromhex(h));j=idx[i]
            assert np.all(f.ix[list(H)].sum(axis=0)+f.ix[j]==0)
            S[canonical(j,H)]+=v[0]
    return S
def grad(S):
    G=Counter();D=Counter()
    for (i,H),v in S.items():
        A=(i,)+H
        Y=v*q[i]/1000
        D[min(tuple(sorted(int(row[b])for b in A))for row in sym)]+=Y
        R=Y/(sum(int(q[j])for j in A)/1000)
        for t,j in enumerate(A):G[canonical(j,A[:t]+A[t+1:])]+=R
    return G,D
def work(S):
    G,D=grad(S)
    T=Counter({k:2*G[k]-S[k]for k in set(G)|set(S)})
    U,_=grad(T)
    assert max(abs(U[k]-G[k])for k in set(U)|set(G))<2e-10
    seen=defaultdict(Counter)
    lam=defaultdict(Counter)
    for (i,H),v in T.items():
        word=(i,H)
        a,b,c=S[word],G[word],T[word]
        l=(int(q[i])+sum(int(q[j])for j in H))/1000
        weight=prod(factorial(m)*iv[t]**m for t,m in Counter(H).items())/orb(i,H)
        x=seen[len(H)]
        for name,t in [('original',a),('gradient',b),('reflected',c)]:
            x[name]+=weight*t*t
            x[name+'_negative']+=weight*t*t/l
        x['defect']+=weight*b*(a-b)
        x['off_camera']+=weight*c*c*(int(q[i]) not in [11974,47974,20974])
        lam[len(H),l]['test']+=weight*(a*a-c*c)
    assert max(abs(t['test'])for t in lam.values())<1e-12
    return T,D,{n:dict(r)for n,r in seen.items()}
def exact_labels(X):
    return np.array([sum((int(h)+1)<<((len(H)-j-1)*7)for j,h in enumerate(H))for H in X],dtype=np.uint64)
def combined(parts):
    if len(parts)==1:return parts[0]
    idx0=np.unique(np.concatenate([a for a,b in parts]))
    values=np.zeros((len(idx0),2))
    for ids,v in parts:values[np.searchsorted(idx0,ids)]+=v
    return idx0,values
def projected(S,T,D):
    ops=raw()
    parts=[]
    with native()as api:
        for i in sorted(set(i for i,h in T)):
            rows=[H for j,H in T if j==i]
            M0=np.array([[S[i,H],T[i,H]] for H in rows])
            p=f.ms[i]
            table0=fixed(p,ops)
            for a in range(0,len(rows),90):
                x=slice(a,a+90)
                ids,M=prop(api,table0,rows[x],p,True)
                parts.append((ids,M@M0[x]))
                if sum(len(i)for i,t in parts)>800000 and len(parts)>3:parts=[combined(parts)]
            print(i,len(rows),sum(len(i)for i,t in parts),flush=True,file=sys.stderr)
            del table0
    ids,v=combined(parts)
    m=np.zeros((len(ids),3))
    m[:,0:2]=v
    m[:,2]=-v[:,0]
    inds=exact_labels(D)
    pos=np.searchsorted(ids,inds)
    assert np.array_equal(inds,ids[pos])
    m[pos,2]+=2*np.array(list(D.values()))
    out={}
    g={(int(word(tuple(bytes.fromhex(h))))):u*prod(iv[j]for j in bytes.fromhex(h)) for h,w,u in f.read('density_adjoint4/g.json')}
    # Every key in the mass trial is a closed representative.
    at=np.zeros(len(ids))
    for y,x in g.items():
        j=np.searchsorted(ids,y)
        if j<len(ids) and int(ids[j])==y:at[j]=x
    sq=np.zeros((7,3));neg=np.zeros_like(sq);cent=np.zeros_like(sq)
    pair=np.zeros((7,3,3))
    for a in range(0,len(ids),20000):
        u=slice(a,a+20000)
        d,l,w=metrics(ids[u],None)
        for k in range(7):
            mask=d==k
            val=m[u][mask]
            sq[k]+=(val*val).T@w[mask]
            cent[k]+=val.T@at[u][mask]
            if k:
                r=w[mask]/l[mask]
                neg[k]+=(val*val).T@r
                pair[k]+=(val.T*r)@val
    assert np.allclose(sq[:,2],json.loads((here/'fees.json').read_bytes())['static']['n2'])
    for j,label in enumerate(('raw','reflection','direct')):
        out[label]=dict(norm=np.sqrt(sq[:,j]).tolist(),negative=np.sqrt(neg[:,j]).tolist(),
            Hminus=np.sqrt(neg[:,j].sum()),center=cent[:,j].tolist(),mean=cent[:,j].sum())
    y=pair.sum(axis=0)
    d=y[1,1]+y[2,2]-2*y[1,2]
    a=(y[2,2]-y[1,2])/d
    out['best']={'alpha':a,'Hminus':sqrt(y[2,2]-a*a*d),'center':(a*cent[:,1]+(1-a)*cent[:,2]).sum()}
    return out
if __name__=='__main__':
    S=vector();T,D,meta=work(S)
    print(len(S),len(T),meta,flush=True)
    if '--meta'in sys.argv:raise SystemExit()
    d=dict(vector=meta,source=projected(S,T,D))
    print(json.dumps(d,indent=1))
    if '--store'in sys.argv:
        with (folder/'pilot.json').open('x',encoding='ascii')as stream:json.dump(d,stream,indent=1);stream.write('\n')
    else:
        orig=json.loads((folder/'pilot.json').read_bytes())
        for j in ['raw','reflection','direct']:
            for k,v in d['source'][j].items():np.testing.assert_allclose(v,orig['source'][j][k],rtol=1e-8,atol=1e-9)
