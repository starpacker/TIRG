"""Common callable estimates. Quantity and indices are defined in PROOF.md."""
from schur import *
from translate import support_shift,gradient_trial
from functools import lru_cache
@lru_cache(maxsize=1)
def aux(m,n,k=None,cam=False):
    return box(m,n,k,cam)
@cache
def base(m,n):
    return [estimate(m,d,s)for d in range(4)for s in range(d+1)if m+d-2*s==n]
def positive(E):
    assert all(type(x)in (F,int) and x>=0 for x in E.values())
    return {i:x for i,x in E.items()if x}
def marked_one(m,n,E,cam=False):
    E=positive(E)
    assert set(E)<=set(support(m)) and 3<=m<=9 and 1<=n<=m+3
    if not E:return F(0)
    # Sources with one fixed input rank m. Try both uniform and data-weighted vectors.
    rows=aux(m,n,None,cam)
    caps=[]
    for wt in (True,False):
        V={}
        for (j,K),y in E.items():
            u=ceil(root(y)*10**12)if wt else 1
            V[j,K,0]=2*u
            V[j,K,1]=10*u
        U=charges(m,rows,V)
        caps.append(root(sum(U[g]*v for g,v in E.items())))
    if cam:return min(caps)
    # Unrestricted and count-only alternatives require no frequency concentration.
    caps.append(sum(root(sum(v*row['band'].get(K,F(0))**2 for (j,K),v in E.items()))for row in base(m,n)))
    W,_=matrix(m,n)
    x={j:root(sum(w for (b,K),w in E.items()if b==j))for j in range(2,m+2)}
    caps.append(root(sum(sum(v*x[j]for j,v in enumerate(row,2))**2 for row in W)))
    return min(caps)
def marked(E,direct=False):
    """E[(m,j,K)] is squared vector norm after averaging. Return bounds on scalar H^-1 norms.
    Returns output ranks 1..12, from input ranks 3..9. Missing keys assert zero input.
    The constant term is omitted. It can arise only from m=3."""
    E=positive(E)
    assert all(3<=m<=9 for m,j,K in E)
    out={i:F(0)for i in range(1,13)}
    for m in sorted(set(x[0]for x in E)):
        sub={(j,K):x for (r,j,K),x in E.items()if r==m}
        for n in range(max(1,m-3),m+4):
            u=marked_one(m,n,sub,direct)
            if direct and n==m+1:u+=2*root(sum(sub.values()))
            out[n]+=u
    return out
def flow_column(r,k,E):
    """Time-independent weights of the H^-1 source D.grad, for each input bin.
    r is the scalar degree. k is the nonzero integer momentum, e.g. (1,0,0).
    Yields (n,weights), n output scalar degree, weights[(j,K)] its squared coefficient
    applied to Lambda times the input squared scalar norm."""
    assert r>=2 and type(k)is tuple and len(k)==3 and sq(k)
    m=r-1
    E=positive(E)
    assert set(E)<=set(support_shift(m,k))
    V=gradient_trial(m,k,None)
    U={key:z for key,z in V.items()if key[:2]in E}
    W={key:z*ceil(10**9*root(E[key[:2]]*rate(r,key[1])))for key,z in U.items()}
    for n in range(max(1,m-3),m+4):
        a=aux(m,n,k)
        candidates=[charges(m,a,y,True)for y in (U,W)]
        yield n,min(candidates,key=lambda c:sum(v*c[b]*rate(r,b[1])for b,v in E.items()))
def exp_up(x,N=24):
    assert 0<=x<N+1
    a=y=F(1)
    for i in range(1,N+1):
        a=a*x/i;y+=a
    return y+a*x/(N+1-x)
def propagator(k,E,time):
    """Rational gamma-L2 bound on P_t f−OU_t f. E[(r,j,K)] is squared scalar norm.
    f must be supported entirely on the given input ranks, all at momentum k."""
    assert type(time)in (int,F) and 0<=time<=F(2,125)
    if not time:return F()
    E=positive(E)
    inputs=[]
    for r in sorted({a[0]for a in E}):
        a={(j,K):v for (t,j,K),v in E.items()if t==r}
        inputs.append((r,a,list(flow_column(r,k,a))))
    z=[]
    for b,eta in [(F('40.497'),F('.68261479')),(F('43.27802432937124'),F('.632310375'))]:
        terms=Counter()
        for r,a,weights in inputs:
            def damping(K):
                L=rate(r,K)
                return L*(1-1/exp_up(2*time*(L+b),64))/(2*(L+b))
            vals={key:damping(key[1])*x for key,x in a.items()}
            for n,v in weights:terms[n]+=root(sum(v[key]*y for key,y in vals.items()))
        z.append(exp_up(b*time)*root(sum(x*x for x in terms.values())/(2*(1-eta))))
    return min(z)
if __name__=='__main__':
    case={(7,7,28):F(1)}
    mark=marked(case)
    print('reflected', {k:ceil6(v)for k,v in mark.items()})
    print('direct', {k:ceil6(v)for k,v in marked(case,True).items()})
    print('flow at .004',ceil6(propagator((1,0,0),{(7,7,29):F(1)},F('.004'))))
