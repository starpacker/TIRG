"""Actual stationary L controls. Gaussian finite-coordinate pilot with full leakage."""
from screen import *
transforms=[{x:tuple(v[i]*x[p[i]] for i in range(3)) for x in order}
             for p in permutations(range(3)) for v in product((-1,1),repeat=3)]
@cache
def canon(S):
    if not S:return ()
    return min(tuple(sorted(map(z.__getitem__,S))) for z in transforms)
@cache
def var(S):return F(cov(S)*mult(S),len({tuple(sorted(map(z.__getitem__,S))) for z in transforms}))
def action(S):
    ans=Counter({S:-rate(S)})
    for U,a in first(S).items():ans[canon(U)]+=a
    return {k:v for k,v in ans.items() if v}
def run():
    import numpy as np
    doc=json.loads((here/'screen.json').read_bytes())
    tags={canon(S):i for S,i in target().items() if S}
    orig={S:F(doc['rows'][i]['raw']) for S,i in tags.items()}
    labels=sorted(tags,key=lambda S:-abs(float(orig[S]))*float(var(S))**.5)
    controls=[k for k in labels if len(k)<=6]
    cols=[action(S) for S in controls]
    all_keys=sorted(set(tags).union(*map(set,cols)))
    nz=[k for k in all_keys if k]
    W=np.array([float(var(k))**.5 for k in nz])
    b=W*np.array([float(orig.get(k,0)) for k in nz])
    A=W[:,None]*np.array([[float(d.get(k,0)) for d in cols] for k in nz])
    g=[t.get((),F()) for t in cols]
    # Restrict the trial to gamma L psi = 0. Eliminate this row exactly after proposal.
    J=np.eye(len(g))
    if any(g):
        u=max(range(len(g)),key=lambda i:abs(g[i]))
        J[u]-=np.array([float(v/g[u]) for v in g])
        J=np.delete(J,u,axis=1)
    def trial(fixed):
        K=J if fixed else np.eye(len(g))
        cp=K@np.linalg.lstsq(A@K,-b,rcond=None)[0]
        c=[F(f'{v:.10g}') for v in cp]
        if fixed and any(g):c[u]-=sum(w*v for w,v in zip(c,g))/g[u]
        if fixed:assert not sum(w*v for w,v in zip(c,g))
        full=Counter()
        for a,t in zip(c,cols):
            for k,v in t.items():full[k]+=a*v
        def root(v):return f'{sum(decimal(x) for x in v).sqrt():.16E}'
        norm0=root(var(k)*v*v for k,v in orig.items())
        norm1=root(var(k)*(v+full[k])**2 for k,v in orig.items())
        leak=root(var(k)*x*x for k,x in full.items() if k not in orig and k)
        norm2=root(var(k)*(orig.get(k,F())+full[k])**2 for k in nz)
        return dict(controls={tags[S]:str(v) for S,v in zip(controls,c)},orbits=len(all_keys),
                 projected_before=norm0,projected_after=norm1,additional_norm_outside_projection=leak,
                 new_center=f'{decimal(full[()])+D(doc["rows"]["constant"]["raw"]):.16E}',
                 new_centered_norm_if_omitted_target_is_zero=norm2)
    return dict(scope="L psi has zero physical expectation. Omitted T coefficients unknown.",
                fixed_center=trial(True),variable_center=trial(False))
if __name__=='__main__':print(json.dumps(run(),indent=1))
