"""Certify angular majorants, no confidence events added."""
from cubic_cost import *
from goal03_dynamic.six_static2.check import (upper,lower,power,down,beta,interval,np)
from goal03_dynamic.six_static2.check import up as upfloat


def certify(terms,d0,d1,cap,shells):
    dmax=len(shells)
    boxes=np.ones((1,dmax),np.int64)
    levels=total=closed=0
    indices=[sorted(set(legs[d] for _,legs in terms)) for d in range(dmax)]
    U,V,T=map(lower,(d0,d1,cap))
    while len(boxes):
        assert levels<43 and len(boxes)<300000,(levels,len(boxes))
        total+=len(boxes)
        lookup=[]
        ends=[]
        for d in range(dmax):
            ids,inv=np.unique(boxes[:,d],return_inverse=True)
            ids=list(map(int,ids.tolist()))
            inv=inv.reshape(-1)
            lookup.append({(h,g):np.array([beta(k,h,g) for k in ids])[inv]
                           for h,g in indices[d]})
            ends.append(np.array([[float(y) for y in interval(k)] for k in ids])[inv])
        left=np.array([x[:,0] for x in ends])
        weight=0.
        for d in reversed(range(dmax)):
            step=shells[d]-(shells[d-1] if d else 0)
            weight=down(left[d]*down(step+weight))
        denom=down(U+down(V*weight))
        assert denom.min()>0
        bound=np.zeros(len(boxes))
        for factor,legs in terms:
            val=factor
            for d,leg in enumerate(legs):
                val=upfloat(val*lookup[d][leg])
            bound=upfloat(bound+val)
        bad=bound>down(T*denom)
        closed+=len(boxes)-int(bad.sum())
        boxes=boxes[bad]
        if not len(boxes):break
        right=np.array([x[:,1] for x in ends])[:,bad].T
        length=right-left[:,bad].T
        axis=(length/np.maximum(right,[.001,.2,.3][:dmax])).argmax(axis=1)
        ids=np.arange(len(boxes))
        boxes[ids,axis]*=2
        spare=boxes.copy()
        spare[ids,axis]+=1
        boxes=np.concatenate((boxes,spare))
        levels+=1
    assert total==2*closed-1
    return dict(depth=levels,accepted_leaves=closed)


def group(r,rows,slot,data):
    S,B,e=costs(r)
    plain=sum(C*power(S,F(sum(name))/r) for name,C,_ in rows)
    if all(not sum(x[1:]) for x,_,_ in rows):
        return {'upper':out(plain)}
    proposal=data[str(r)]
    lam=F(proposal['lam'])
    cap=F(proposal['cap'])
    assert 0<lam<1
    base=F()
    terms=[]
    shells=[k for i,k in enumerate(K) if slot==1 or i!=slot]
    for name,C,_ in rows:
        theta=F(proposal['theta'][','.join(map(str,name))])
        alpha=F(sum(name))/r
        assert theta>0 and 0<alpha<=1
        rt=C*power(theta,alpha)
        base+=(1-alpha)*rt
        if slot!=1:assert not name[slot+1]
        v=[x/(2*alpha) for i,x in enumerate(name) if slot==1 or i!=slot+1]
        legs=[(sum(v[d+1:]),v[d]) for d in range(len(shells))]
        terms.append((upper(rt*alpha/theta),legs))
    result=certify(terms,lam/S+(1-lam)*e/B,(1-lam)/B,cap,shells)
    result.update(intercept=out(base),cap=str(cap),upper=out(base+cap))
    return result


def report():
    assert __debug__ and orbit()==24
    seeds=json.loads((here/'anchors.json').read_text(encoding='utf8'))
    result={}
    for slot in (0,1,2):
        for Z in (6,8):
            tag='adc'[slot]+str(Z)
            val,groups=table(slot,Z)
            assert sum(map(len,groups.values()))==(Z+1)*(15 if slot!=1 else 27)-1
            summary={}
            for r,rows in groups.items():
                summary[str(r)]=group(r,rows,slot,seeds[tag])
            cost=val+sum(F(x['upper']) for x in summary.values())
            result[tag]=dict(upper=out(cost),gaussian=out(val),groups=summary)
            print(tag,out(cost),file=sys.stderr,flush=True)
    return result


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
