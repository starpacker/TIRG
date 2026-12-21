"""Multinomial signatures for transverse and constant displacement sharing."""
from check import *
from itertools import combinations
@cache
def jets(z,ha):
    m=Counter({(0,0):F(1)})
    for k in ha:m.update({(b+1,r+k):u*(k+S.m) for (b,r),u in m.items()})
    return {(g+b,b,r,z+len(ha)-g-b):u*comb(z,g)*S.m**g/fac(g+b)
             for g in range(z+1) for (b,r),u in m.items() if 1<=g+b<=7}
def mixed_rows(raw):
    c=Counter()
    agg=defaultdict(Counter)
    for H,v in raw.items():
        if H and v:
            z,ha,r=meta(H)
            c[z,ha]+=v*v*r
    for s,mass in c.items():
        for (j,b,r,d),e in jets(*s).items():
            agg[j][b,r,d]+=mass*e
    return agg
@cache
def planes(j,p,b,r):
    a=A.inputs[str(p)]
    w=[1/F(a['s'])**p]
    for k in range(1,min(j,p//2)+1):
        step=a['steps'][str(k)]
        v=F(comb(b,k),comb(j,k))
        w.append(v/F(step['moment']))
        w.append(v*F(r,max(b,1))/F(step['gradient']))
    w.extend(1/x+F(r,j)/y for x,y in supports(p))
    return w
def dose(j,p,row):
    import scipy.optimize as so
    u=F(j,p-j) if p>j else F(1)
    w=Counter()
    for (b,r,d),z in row.items():w[b,r]+=z*u**d
    w={i:F(ceil(x*10**26),10**26) for i,x in w.items()}
    a=np.array([float(x) for x in w.values()])
    C=[planes(j,p,b,r) for b,r in w]
    V=np.array(C,dtype=float)
    L=V.shape[1]
    u=a.sum()
    def value(x):
        d=V@x
        y=a/(d+1e-60)
        return y.sum(),-V.T@(y/(d+1e-60))
    z=so.minimize(value,np.ones(L)/L,method='SLSQP',jac=True,bounds=[(0,1)]*L,
            constraints=[dict(type='eq',fun=lambda y:y.sum()-1,jac=lambda y:np.ones(L))],options=dict(ftol=1e-12,maxiter=100)).x
    y={i:round(v*1e9) for i,v in enumerate(z) if v>1e-9}
    den=sum(y.values())
    assert min(y.values())>0
    return root(F(A.inputs[str(p)]['s'])**(2*j-p)*sum(v*den/sum(V[i]*x for i,x in y.items()) for v,V in zip(w.values(),C))),y
def combine(raw):
    rows=mixed_rows(raw)
    out={}
    for j,row in sorted(rows.items()):
        out[j]=min((x,p,y) for p in range(j+j%2,2*j+1,2) if p>j for x,y in [dose(j,p,row)])
    return out
if __name__=='__main__':
    extend()
    w=json.loads((here/'controls.json').read_bytes())
    for label in (list(w)[-1],'T1+T2'):
        C=combine(assemble(label.split('+'),w[label]))
        print(label, {k:(round(float(v),4),p) for k,(v,p,y) in C.items()},flush=True)
