"""Exact vector Wick bin price of the first hidden Poisson field for actual drift."""
from conditional_lift import *
sys.path.insert(0,str(root/'density_gradient_cost'))
import gradient as gr
from math import ceil,comb,isqrt
P0=10**45
def enc(k):return k[0]+32*k[1]+1024*k[2]
def rootup(x,n):
    t=10**25;v=x*t**n;a=0;b=t
    while b**n<v:b*=2
    while b-a>1:
        m=(a+b)//2
        if m**n>=v:b=m
        else:a=m
    return F(b,t)
def transfer(a,b):
    s=tr.sigma
    return a+s*tr.sq(b-a*a)if a*a*(1+s*s)<=b else tr.sq((1+s*s)*b)
def calc(k):
    M,V0=build(k)
    B=[[Counter()for _ in range(d+1)]for d in range(4)]
    exact=F()
    for i,tab in M.items():
        assert i not in VS
        for H,x in tab.items():
            assert add(i,total(H))==k
            d=len(H)
            val=x*x*wc(H);exact+=val
            z=ceil(P0*val/fac(d));W=list(map(enc,H))
            for j in range(d+1):
                for T in combinations(W,j):B[d][j][sum(T)]+=z
    for d,rows in enumerate(B):
        for j,R in enumerate(rows):
            R.setdefault(0,0)
            assert sum(R.values())==sum(rows[0].values())*comb(d,j)
    bb=[[{p:F(v,P0*comb(d,j))for p,v in a.items()}for j,a in enumerate(row)]for d,row in enumerate(B)]
    # graph transfer handles a zero rank as long as its zero-mass bin is present.
    result=gr.budget(bb);gg=sum(F(z)for z in result['by'])
    assert gg>=exact
    m={int(i):F(x)for i,x in result['moments'].items()}
    out={str(p):fmt(rootup(transfer(m[p],m[2*p]),p))for p in [2,4,6,8,12,16,24,32]}
    return dict(exact_gamma2=fmt(exact),row_Lp=out,raw=result)
def main():
    rows={}
    for k in V[:3]:
        rows[str(k)]=calc(k);print(k,rows[str(k)]['row_Lp'],flush=True)
    norms={str(p):fmt(tr.sq(2*sum(F(x['row_Lp'][str(p)])**2 for x in rows.values())))for p in [2,4,6,8,12,16,24,32]}
    out=dict(scope='true stationary Hilbert-Schmidt moments of M, not physical conditional current upper',rows=rows,M_Lp=norms)
    (here/'M_moments.json').write_text(json.dumps(out,indent=2)+'\n')
    print('full',norms,flush=True)
if __name__=='__main__':main()
