"""Fourth moment of the degree-four visible P remainder with coupled ±k momentum strips."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_fisher_p'))
import direction as d
from direction import F,up,p,fac,comb,perm,times,pieces,lift,text
from collections import Counter
def strip(B,k,j):
    mass=B[j]
    a=1024*k[0]+32*k[1]+k[2]
    T=[(s*i,s*(a-i),up(v)/2)for i,v in mass.items()for s in (-1,1)if v]
    def push(x):
        u=Counter()
        for i,l,c in T:u[l]+=c*x[i]
        v=Counter()
        for i,l,c in T:v[i]+=c*u[l]
        return v
    x={i:F(1)for i,l,c in T}
    bound=F()
    for t in range(24):
        y=push(x)
        r=max(y[i]/x[i]for i in y)
        if not t or r<bound:bound=r
        w=max(y.values())
        x={i:F(max(1,d.ceil(v/w*10**24)),10**24)for i,v in y.items()}
    return bound
def price(M,k,norms=None):
    L=16;b=4
    r=fac(b)*M[0][0]/2
    a=min(r/fac(b),strip(M,k,1)if norms is None else norms[0])
    c=min(r/fac(b),strip(M,k,2)if norms is None else norms[1])
    sv=[F(),a,c,a]
    mat=[[F()for _ in range(L+1)]for _ in range(L+1)]
    norms=[]
    for n in range(L+1):
        v=r+(norms[n-b] if n>=b else F())
        for j in range(1,b):
            v+=comb(b,j)**2*fac(j)*perm(n,b-j)*sv[j]
            m=n+b-2*j
            if n>=j and m<=L:mat[m][n]+=comb(b,j)*up(perm(n,j)*perm(m,b-j)*sv[j])
        norms.append(v)
        if n+b<=L:
            mat[n+b][n]+=up(v);mat[n][n+b]+=up(v)
    pos,conj=pieces({4:M})
    g4=min(sum(pos),sum(conj))
    v=times(mat,times(mat,[F(1)]))
    y=[min(up((a+2*b)/8),c)for a,b,c in zip(pos,conj,v)]
    z=times(mat,times(mat,y))
    g8=F(256,70)*sum(a*a for a in z)
    val=lift([F(8,3)*a for a in z],g4,g8)
    return up(val),dict(g4=text(g4,36),g8=text(g8,36),price2=text(up(val)),strips=[text(t,36)for t in sv[1:]])
def run():
    rows={};a=F()
    for k,W in p.polys():
        M=p.bins({i:v for i,v in W.items()if len(i)==4},k)[4]
        x,row=price(M,k)
        print(k,row,flush=True)
        a+=2*x
        rows[str(p.K[k])]=row
    v=F(p.load('density_fisher_p/checked.json')['norm']['Q4'])
    return dict(rows=rows,p=text(up(a)),q=text(v),delta=text(2*up(a)+v))
if __name__=='__main__':
    assert __debug__
    data=run()
    print(data['p'],data['q'],data['delta'])
    f=here/'residual.json'
    if '--store'in sys.argv:
        with f.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(f.read_bytes())
