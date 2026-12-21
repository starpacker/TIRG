"""Joint optimum of the global L2 comparison for 102 true generator controls."""
from quick import *
DIG=10**31
E=48*L**10
D=DIG*B
DEN=E*D**2
eps=F('1e-20')
def base():
    t=read('signed_caps/checked')['additional']['72']
    return dict(reference=F('7.95416'),current=10**6*F(t['partial_lower']))
def build(weight=lambda u:1,divisor=1,eps0=eps):
    cols,coeff=assemble_input()
    n=len(cols)
    assert n==102
    gram=[[0]*(n+1) for _ in range(n+1)]
    saved=defaultdict(list)
    colmean=[0]*(n+1)
    # entries saved at the common scale D.
    assert eps0**2*divisor>sum((h-x)**2*S.var(dec(u))*10**12*weight(u) for u,(x,h) in coeff.items())
    for a,H in enumerate(cols+[None]):
        if H is None:col={u:floor_int(v*10**6*D) for u,(v,_) in coeff.items()}
        else:col={u:b*DIG for u,b in column(H).items()}
        colmean[a]=col.pop(b'',0)
        if H:
            assert F(colmean[a],D)==S.final(dec(H),())
        for U,v in col.items():
            if not v:continue
            assert len(U)<=10
            w,k=divmod(mul(U)*500**len(U)*E,orbit(U)*prod(q[h] for h in U))
            assert not k
            w*=v*weight(U)
            gram[a][a]+=w*v
            for b,x in saved[U]:
                gram[a][b]+=w*x
            saved[U].append((a,v))
    for a,row in enumerate(gram):
        for b in range(a):gram[b][a]=row[b]
    return gram,colmean,len(saved)
def pos(G,d,u,den=DEN,eps0=eps):
    n=len(d)
    assert u>0
    t=d[:-1]+[d[-1]+u*eps0]
    # Floor the matrix on a decimal grid. Subtract n I after every elimination.
    scale=10**44
    A=[[0]*n for _ in range(n)]
    for i in range(n):
        for k in range(i+1):
            A[i][k]=int((scale*(u*u*F(G[i][k],den)-t[i]*t[k]))//1)-n*(i==k)
    pivots=[]
    for i in range(n):
        h=A[i][i]
        assert h>0
        pivots.append(h)
        for k in range(i+1,n):
            if A[k][i]:
                for l in range(i+1,k+1):
                    A[k][l]+=(-A[k][i]*A[l][i])//h
            A[k][k]-=n
    return j.lower(F(min(pivots),scale))
def solve(g,m,delta,v):
    n=len(m)
    u=list(map(F,v['direction']))+[F(1)]
    d=[F(x,D) for x in m[:-1]]+[F(m[-1],D)+delta]
    d1=sum(x*y for x,y in zip(d,u))
    e1=j.root(sum(x*y*z for x,row in zip(u,g) for y,z in zip(u,row))/DEN)+eps
    sigma=F(v['upper_test'])
    assert d1>0 and d1/e1<sigma and sigma-d1/e1<F('1e-7')
    return dict(center_lower=j.lower(d1-delta),rms_upper=j.upper(e1),partial_lower=str(delta),
       success_if_sigma_below=j.lower(d1/e1),no_pass_if_sigma_at_least=str(sigma),
       min_schur=j.lower(F(pos(g,d,sigma))))
def propose(g,m,delta):
    import numpy as np
    A=np.array([[v/DEN for v in a] for a in g])
    d=np.asarray([v/D for v in m])
    d[-1]+=float(delta)
    inv=np.linalg.solve(A,d)
    assert inv[-1]>0
    z=float(d@inv)**.5
    return dict(direction=[f'{x:.12g}' for x in inv[:-1]/inv[-1]],upper_test=f'{z+1e-8:.10f}')
def run():
    g,m,n=build()
    if '--propose' in sys.argv:return {k:propose(g,m,d) for k,d in base().items()}
    x=json.loads((here/'directions.json').read_bytes())
    return dict(unit='1e-6',stationary_controls=102,nonconstant_wick_orbits=n,
      coefficient_error=str(eps),rows={k:solve(g,m,d,x[k]) for k,d in base().items()},
      density_assumed=False,full_sign=None)
if __name__=='__main__':print(json.dumps(run(),indent=1))
