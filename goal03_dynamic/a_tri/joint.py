"""Certificate for the seven requested physical projections. Does not price the complement."""
from sign import *
from share import planes
def moment(j,p,w,weights):
    # Any positive combination of valid supports is valid after normalization.
    y={int(i):int(c) for i,c in weights.items()}
    assert min(y.values())>0 and min(y)>=0
    den=sum(y.values())
    a=F(A.inputs[str(p)]['s'])**(2*j-p)
    return root(a*sum(v*den/sum(planes(j,p,b,r)[i]*c for i,c in y.items()) for (b,r),v in w.items()))
def proposal(j,p,w):
    import scipy.optimize as so
    L=[planes(j,p,b,r) for b,r in w]
    a=np.array([float(v) for v in w.values()])
    V=np.array(L,dtype=float)
    n=V.shape[1]
    def value(x):
        d=V@x
        y=a/(d+1e-60)
        return y.sum(),-V.T@(y/(d+1e-60))
    z=so.minimize(value,np.ones(n)/n,method='SLSQP',jac=True,bounds=[(0,1)]*n,
            constraints=[dict(type='eq',fun=lambda y:y.sum()-1,jac=lambda y:np.ones(n))],options=dict(ftol=1e-11,maxiter=80)).x
    y={i:round(v*1e9) for i,v in enumerate(z) if v>1e-9}
    k=int(np.argmin(np.sum(a[:,None]/(V+1e-60),axis=0)))
    if (V[:,k]>0).all() and (not y or not (V[:,list(y)].sum(axis=1)>0).all() or
            moment(j,p,w,{k:1})<=moment(j,p,w,y)):y={k:1}
    return y
def joint_run():
    names=['T1','T2','H0','H1','H2','H3','H4']
    extend()
    control=json.loads((here/'more.json').read_bytes())['+'.join(names)]
    raw=assemble(names,control)
    assert set(control)==set(tags)
    assert raw[()]==sum(F(v)*unit*S.final(tags[k],())/S.rate(tags[k]) for k,v in control.items())
    assert all(F(bounds[u][1])-F(bounds[u][0])<=F('1e-31') for u in names)
    assert sum(1/x for x in S.q.values())<4 and F(A.inputs['8']['s'])<=1
    debit=F('1e-14')
    assert debit>7*F('1e-31')*unit*12*3**7*(2+105*4**4)
    J=groups(raw)
    assert all(len(h)==2**len(s) and all(l in h and 0<=d<=10-j for l,d in u)
               for (j,(s,h)),u in J.items())
    rows=reduce_jet(J)
    assert max(map(len,raw))==10
    if '--propose' in sys.argv:
        result={}
        for (j,p),w in rows.items():
            y=proposal(j,p,w)
            cost=moment(j,p,w,y)
            if j not in result or cost<result[j][0]:result[j]=(cost,p,y)
        return {j:[p,y] for j,(_,p,y) in sorted(result.items())}
    choices=json.loads((here/'planes.json').read_bytes())
    prices={}
    for j in range(1,11):
        p,y=choices[str(j)]
        assert j<p<=min(2*j,14) and p%2==0
        prices[j]=moment(j,p,rows[j,p],y)
    err=sum(prices.values())+debit
    center=raw[()]
    return dict(unit='1e-6',tags=names,stationary_corrections=len(control),
        wick_orbits=sum(bool(v) for v in raw.values()),interval_debit=upper(debit),
        center=[lower(center),upper(center)],ranks={k:upper(v) for k,v in sorted(prices.items())},
        error=upper(err),contribution=[lower(center-err),upper(center+err)],
        complement_unpriced=True,full_sign=None,gate_D=False)
if __name__=='__main__':print(json.dumps(joint_run(),indent=1))
