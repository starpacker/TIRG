"""Universal moment tariffs per history, before any signed lag reweighting."""
from joint import *
def run():
    s=tighten()
    a,b=basis_table(True)
    ctr,data=collect(b)
    force=ph.force()
    dc=force_cost()
    actual={}
    labels=sorted(set(tag[-1] for tag in data))
    for label in labels:
        (k,visible),rest=g.prepare(label)
        ns=2-len(visible)
        marker=dminus(modes(label)[1])
        rate=marker*prod(sides(16,t) for t in rest)
        z=point(label,dc)
        for kind,slot,fac in [('quad','D0',5),('field','pair',1)]:
            row=hybrid(kind,k,visible,ns)
            z[slot]=min(z[slot],rounded(fac*rate*sum(row.values())))
        actual[str(label)]={k:fmt1(v) for k,v in z.items()}
    old={str(tag[-1]):fmt1(sum(g.charge(tag[-1],False,force)[1])) for tag in b}
    projections={}
    for k,i in sorted(ctr):
        group,pairs,rest=by_mark(k,i)
        m=sum(g.bound_group(*group,12,False))
        c=sum(g.bound_group(*g.normal(basis(k),obs(k)),10,True))
        result=dict(reverse=fmt1(m*dminus(i)),forward=fmt1(m*dplus(i)),common=fmt1(c))
        if pairs:
            (r,d),=pairs
            shifts=tuple(sorted(min(b,neg(b)) for b in (r,*rest)))
            result.update(delta=d,contact=fmt1(2*priceblock('plain',zero,shifts,5,8,True)))
        projections[str((k,i))]=result
    return dict(fresh=actual,old=old,projection=projections)
if __name__=='__main__':print(json.dumps(run(),indent=1))
