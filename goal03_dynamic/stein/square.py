"""Wick contraction in the matrix square before the Gaussian graph bound."""
from noise import *
from pathlib import Path

def build():
    # F_m[a,b;u,...] with sum(u,...)=a-b. Hermitian conjugation flips signs.
    n=len(S)
    idx={t:i for i,t in enumerate(S)}
    sq=[K(i) for i in S]
    bins=defaultdict(list)
    sides=[[0]*n for _ in S]
    for a,x in enumerate(S):
        for b,y in enumerate(S):
            bins[sub(x,y)].append((a,b))
            sides[a][b]=K(add(x,y))
    norms=[[0]*n for _ in range(3)]
    roots=[fixed(-e1/q(k),F(1)) for k in sq]
    norms[0]=[u*u for u in roots]
    block={t:np.zeros((len(g),len(g)),dtype=np.int64) for t,g in bins.items()}
    col={t:{a:j for j,(a,b) in enumerate(g)} for t,g in bins.items()}
    one=[{} for _ in S]
    for t,g in bins.items():
        k=K(t)
        for a,b in g:
            if k in ns:
                v=linear(sq[a],sq[b],k)
                norms[1][b]+=v*v
                one[b][a]=v
            for i,j in g:
                val=quadratic(sq[a],sq[b],sq[i],sq[j],sides[b][i],sides[b][n-1-j],not k)
                norms[2][b]+=val*val
                # remaining leg i; contracted leg -j, a-i=b-j
                h=sub(S[a],S[i])
                block[h][col[h][a],col[h][b]]=val
    assert sum(X.size for X in block.values())==599011
    # Scalar block plus h=1 contraction for (1,2),(2,1),(2,2).
    u0=sum((x+y+2*z)**2 for x,y,z in zip(*norms))
    u1=0
    u2=0
    for h,g in bins.items():
        X=block[h]
        assert X.shape[0]<=n and np.max(np.abs(X))<=10**8
        gram=(X@X.T).tolist()
        if h in idx:
            a=idx[h]
            v=[one[a][i] for i,j in g]
            u1+=sum(int(b)**2 for b in X@np.array(v,dtype=np.int64))
        u2+=sum(val*val for row in gram for val in row)
    def unsym(m,j):
        return upper(F(sum(a*b for a,b in zip(norms[m],norms[j])),scale**4))
    def rt(x):return upper(F(x,scale**4))
    # A_m upper bounds unordered contraction before multiplication by d!.
    A=[rt(u0),2*unsym(0,1)+4*rt(u1),
       2*unsym(0,2)+unsym(1,1)+4*rt(u2),2*unsym(1,2),unsym(2,2)]
    return A

def run():
    orig=json.loads(Path(__file__).with_name('noise.json').read_bytes())
    A=build()
    vals=hermite(A,16)
    err=hermite([upper(s)/scale for s in orig['size']],32)
    data={}
    for p in range(4,33,4):
        m=upper(vals[p//2],p)+upper(err[p],p)
        data[p]=dict(M_op=out(m),N_op=out(m/F('1.539')))
    return dict(coefficients=list(map(out,A)),bounds=data)
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
