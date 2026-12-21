"""Independent interval certification of all angular proposals."""
from params import *
from goal03_dynamic.six_static2.check import beta,lower,upper,up as ufp,down as dfp,interval,power
import numpy as np
@lru_cache(None)
def denom(e):
    return np.array([upper(power(F(8,i),e)) for i in range(72,361)])
def certify(rows,proposal):
    theta=list(map(F,proposal['theta']))
    assert len(theta)==len(rows) and min(theta)>0
    cap=F(proposal['cap'])*F('1.04')
    terms=[]
    base=F()
    for ((alpha,a,b,c,d,e,f,g),coef),t in zip(rows,theta):
        assert 0<alpha<=1
        y=coef*power(t,alpha)
        base+=(1-alpha)*y
        terms.append((upper(alpha*y/t),[(a,b),(c,d),(e,f)],g))
    indices=[sorted({q[i] for _,q,_ in terms}) for i in range(3)]
    T=lower(cap)
    boxes=np.ones((1,3),np.int64)
    lev=total=leaves=0
    while len(boxes):
        assert lev<43 and len(boxes)<100000
        total+=len(boxes)
        maps=[]
        limits=[]
        for i in range(3):
            key,ix=np.unique(boxes[:,i],return_inverse=True)
            key=list(map(int,key))
            maps.append({(a,b):np.array([beta(k,a,b) for k in key])[ix.reshape(-1)] for a,b in indices[i]})
            limits.append(np.array([[float(q) for q in interval(k)] for k in key])[ix.reshape(-1)])
        z,t,l=[v[:,0] for v in limits]
        bins=np.maximum(72,np.floor(8*dfp(9+dfp(t*dfp(9+dfp(27*l))))).astype(np.int64))-72
        costs=np.zeros(len(boxes))
        for c,abc,g in terms:
            q=c
            for i,f in enumerate(abc):q=ufp(q*maps[i][f])
            costs=ufp(costs+ufp(q*denom(g)[bins]))
        bad=costs>T
        leaves+=len(boxes)-bad.sum()
        boxes=boxes[bad]
        if not len(boxes):break
        right=np.array([v[:,1] for v in limits]).T[bad]
        left=np.array([v[:,0] for v in limits]).T[bad]
        score=(right-left)/np.maximum(right,[.15,.20,.30])
        for i in range(3):
            if indices[i]==[(0,0)] and not(i and any(g for _,_,g in terms)):score[:,i]=0
        axis=score.argmax(axis=1)
        j=np.arange(len(boxes))
        boxes[j,axis]*=2
        other=boxes.copy()
        other[j,axis]+=1
        boxes=np.vstack([boxes,other])
        lev+=1
    assert total==2*leaves-1
    return dict(base=out(base),support=out(cap),upper=out(base+cap),depth=lev,leaves=int(leaves))
def one(slot,kind):
    k=K[slot]
    location='mark_drift/forward_params.json' if kind=='D' else 'mark_drift/params.json'
    params=read(location)[str(k)][kind]
    base,groups=slots(slot,kind)
    ans={}
    for r,rows in groups.items():
        ans[str(r)]=certify(rows,params['groups'][str(r)])
    seq=estimate(slot,kind)
    rad=base+sum(F(r['upper']) for r in ans.values())
    mean=F(seq['gaussian'])
    return dict(leading_gaussian=str(mean),radius=out(rad),lower='-'+out(rad-mean),upper=out(rad+mean),
            absolute=out(rad+abs(mean)),separated=seq['separated'],individual=seq['new'],base=out(base),groups=ans)
if __name__=='__main__':print(json.dumps({k:{kind:one(s,kind) for kind in ('R','U')} for s,k in enumerate(K)},indent=2))
