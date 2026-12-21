"""Reachable third forms; least squares proposes coefficients, exact triangular cleanup certifies."""
from screen import *
from math import sqrt
GRID=10**22
PATH=here/'proposal.json.gz'

def weight(t):
    i,j,r,M=t
    z=M+(i,j,r)
    return (sum(q[a] for a in z)*prod(factorial(m) for m in Counter(M).values())
            /prod(q[a] for a in M)/orbit(z)[1])
def offer(w,cols,source):
    import numpy as np
    from scipy.sparse import coo_matrix,diags
    from scipy.sparse.linalg import spsolve
    where={t:i for i,t in enumerate(w)}
    A,B,V=[],[],[]
    for i,t in enumerate(cols):
        for x,v in cols[t].items():
            A.append(where[x])
            B.append(i)
            V.append(float(v))
    D=coo_matrix((V,(A,B)),shape=(len(w),len(cols))).tocsr()
    R=diags([1/float(weight(t)) for t in cols])
    b=np.array([float(sum(source[x])/2) for x in w])
    u=R@D.T@spsolve(D@R@D.T,b)
    assert np.max(np.abs(D@u-b))<1e-13
    return [round(float(x)*GRID) for x in u]

def solve(n,source,proposal):
    rows,cols=sparse(n)
    left,done,levels=closure(rows,cols)
    assert not left and set(rows)=={t for t in source if len(t)==n-1}
    if str(n) not in proposal:
        proposal[str(n)]=offer(sorted(rows),cols,source)
    lifts={}
    todo={w:source.pop(w) for w in rows}
    for arg,k in zip(cols,proposal[str(n)],strict=True):
        value=F(k,GRID)
        lifts[arg]=[value,value]
        for w,y in cols[arg].items():
            todo[w]=add(todo[w],[-y*value]*2)
    maxerr=max(abs(x) for v in todo.values() for x in v)
    for w in reversed(list(done)):
        def score(t):return weight(t)/cols[t][w]**2
        arg=min(done[w],key=score)
        z=mul(todo.pop(w),1/cols[arg][w])
        lifts[arg]=add(lifts[arg],z)
        for x,y in cols[arg].items():
            if x!=w:todo[x]=add(todo[x],mul(z,-y))
    assert not todo
    norm=F()
    for arg,x in lifts.items():
        norm+=weight(arg)*max(abs(h) for h in x)**2
        for w,z in image(*arg).items():
            if len(w)<n-1:
                source[w]=add(source.get(w,[F(),F()]),mul(x,-z))
    return lifts,dict(rows=len(rows),cols=len(cols),rank_layers=levels,
                      proposed_error_ceil_1e22=ceil(GRID*maxerr),price_proxy=fmt(norm,-1))

def lower(source):
    out=[]
    for w in sorted([w for w in source if len(w)==3]):
        x=source.pop(w)
        diff=Counter()
        for i,j,r,M,b in select(w):
            for v,y in image(i,j,r,M).items():diff[v]+=b*y
            out.append((i,j,r,M,mul(x,b)))
        assert diff.pop(w)==1
        for v,y in diff.items():
            if y:
                assert len(v)==1
                source[v]=add(source.get(v,[F(),F()]),mul(x,-y))
    return out

def prices(t):
    U={9:F('.09259'),18:F('.051257'),45:F('.02194'),72:F('.01433')}
    total=[F(),F()]
    at_zero=t[()]
    prices={}
    for w,x in sorted(t.items()):
        if not w:continue
        k=K[w[0]]
        if not k:
            assert w==(61,) and x[0]<=0<=x[1]
            continue
        assert len(w)==2 and w[0]+w[1]==122
        n=orbit(w)[1]*2
        at_zero=add(at_zero,mul(x,-1/q[w[0]]))
        y=[1/(1+k+F('4.313')/2+F('1.631')/(4*n)),U[k]]
        total=add(total,bracket(x,y))
        prices[k]=[fmt(x[0]),fmt(x[1],-1)]
    assert at_zero[0]<=0<=at_zero[1]
    return prices,total
def runlift(write=False,path=PATH):
    assert __debug__
    solution={} if write else json.loads(gzip.decompress(path.read_bytes()))
    source=table()
    blocks={}
    upper={}
    for n in (5,6):
        L,blocks[n]=solve(n,source,solution)
        upper[n]=L
    if write:path.write_bytes(gzip.compress(json.dumps(solution,separators=(',',':')).encode(),mtime=0))
    extra=lower(source)
    prices_out,price=prices(source)
    x=json.loads((here.parent/'energy/trial.json').read_bytes())
    floor=F(x['static_part_lower'])+price[0]
    return dict(blocks=blocks,lower_triples=len(extra),signed_power=prices_out,
                static_correction=[fmt(price[0]),fmt(price[1],-1)],before_dynamic_lower=fmt(floor),
                sufficient_L2_strict=fmt(floor/F('1.278')),true_sign=None),upper,extra
if __name__=='__main__':
    print(json.dumps(runlift('--write' in sys.argv)[0],indent=1))
