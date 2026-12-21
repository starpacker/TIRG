"""H^{-1}(gamma) comparison for the fixed 80 coefficients and 102 controls."""
import sys
from pathlib import Path
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'cubic_control'))
import gram as g
from gram import F,q,E,D,DIG,DEN,eps,mul,orbit,prod,read,dec,S,j,json,defaultdict
assert __debug__

def build():
    cols,coeff=g.assemble_input()
    n=len(cols)
    assert n==102
    gram=[[0]*(n+1) for _ in range(n+1)]
    saved=defaultdict(list)
    colmean=[0]*(n+1)
    # Replace every homogeneous weight by <=1e-28 relative overpayment.
    assert eps**2>sum((h-x)**2*S.var(dec(u))*10**12 for u,(x,h) in coeff.items())
    for a,H in enumerate(cols+[None]):
        if H is None:col={u:g.floor_int(v*10**6*D) for u,(v,_) in coeff.items()}
        else:col={u:b*DIG for u,b in g.column(H).items()}
        colmean[a]=col.pop(b'',0)
        if H:assert F(colmean[a],D)==S.final(dec(H),())
        for U,v in col.items():
            if not v:continue
            assert 1<=len(U)<=10
            w,k=divmod(mul(U)*500**len(U)*E,orbit(U)*prod(q[h] for h in U))
            assert not k
            rate=sum(q[h] for h in U)
            assert rate>=1487
            w=-((-w*500)//rate)
            assert w>=10**28+1
            w*=v
            gram[a][a]+=w*v
            for b,x in saved[U]:
                gram[a][b]+=w*x
            saved[U].append((a,v))
    for a,row in enumerate(gram):
        for b in range(a):gram[b][a]=row[b]
    return gram,colmean,len(saved)

def evaluate(G,m,delta,v):
    n=len(m)
    u=list(map(F,v['direction']))+[F(1)]
    d=[F(x,D) for x in m[:-1]]+[F(m[-1],D)+delta]
    center=sum(x*y for x,y in zip(d,u))
    H=j.root(sum(a*b*z for x,row in zip(u,G) for a,b,z in [(x,y,k) for y,k in zip(u,row)])/DEN)
    test=F(v['upper_test'])
    cap=(center/(H+eps))**2
    assert center>0 and cap<test**2 and test**2-cap<F('1e-3')
    return dict(center=j.lower(center-delta),sobolev=j.upper(H+eps),partial=str(delta),
                success_if_ZI_below=j.lower(cap),optimum_at_fixed_midpoint_below=j.upper(test**2*F(10**28+1,10**28)),
                min_pivot=g.pos(G,d,test))
def run():
    G,m,n=build()
    if '--propose' in sys.argv:return {k:g.propose(G,m,d) for k,d in g.base().items()}
    x=json.loads((home/'directions.json').read_bytes())
    return dict(unit='1e-6',orbits=n,upper_test_scope='fixed lower coefficients and frozen control space only',
                rows={k:evaluate(G,m,d,x[k]) for k,d in g.base().items()})
if __name__=='__main__':print(json.dumps(run(),indent=1))
