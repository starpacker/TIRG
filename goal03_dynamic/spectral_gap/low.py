"""A signed inverse-energy Gram matrix, using every invariant mode below a cutoff."""
from modes import *
from hashlib import sha256
assert __debug__
def run(R=90,C=F('1.011')):
    cols=states(R)
    n=len(cols)
    assert all(0<rate(v)<500*R and canon(v)==v and mom(v)==zero for v in cols)
    T=10**58
    def scale(u):
        r=normal(u)
        k=(r.denominator.bit_length()-r.numerator.bit_length())//2
        return 2**(k+95)
    # For each signed reciprocal use the lower endpoint, so the assembled
    # matrix is below -M in the positive semidefinite order.
    D=[scale(u) for u in cols]
    H=[[0]*(i+1) for i in range(n)]
    stored=defaultdict(list)
    reserved={}
    for i,U in enumerate(cols):
        ps=column(U)
        for v,x in ps.items():
            if not x:continue
            if v not in reserved:
                delta=rate(v)-500*R if v else 500*R*(C-1)
                assert delta
                reserved[v]=(-T*500*normal(v)/delta)//1
            wgt=reserved[v]
            value=x*D[i]
            c=wgt*value
            H[i][i]+=c*value
            for j,z in stored[v]:H[i][j]+=c*z
            stored[v].append((i,value))
    assert {u for u,v in reserved.items() if v>0}==set(cols)
    count=len(reserved)
    del stored,reserved
    N=10**28
    den=T*B*B*2**190
    pivots=[]
    for i,t in enumerate(H):
        for k,v in enumerate(t):H[i][k]=v*N//den
        H[i][i]-=n
    for i in range(n):
        d=H[i][i]
        assert d>0,(i,d)
        pivots.append(d)
        for j in range(i+1,n):
            if H[j][i]:
                for k in range(i+1,j+1):
                    if H[k][i]:H[j][k]+=(-H[j][i]*H[k][i])//d
            H[j][j]-=n
    hist=Counter(rate(u) for u in cols)
    return dict(R=R,C=str(C),negative_modes=n,expanded=count,
                real_modes_by_rate={k:v for k,v in sorted(hist.items())},
                minimum_pivot=str(F(min(pivots),N)),pivots_sha256=sha256(str(pivots).encode()).hexdigest(),
                scope='Z<=C+energy/R on the kernel of the listed stationary equations',
                upper_on_Z_alone=None)
if __name__=='__main__':print(json.dumps(run(109,F('1.013')) if '--high' in sys.argv else run(),indent=1))
