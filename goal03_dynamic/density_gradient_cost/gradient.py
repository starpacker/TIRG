"""Fixed signed k, all Fourier derivative directions. Integral upper arithmetic."""
from pathlib import Path
import sys
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_hodge_second'))
from forms import *
from math import ceil,perm
from functools import cache
from decimal import Decimal,localcontext,ROUND_CEILING
modes=((1,0,0),(1,1,0),(1,2,0))
target={hd.K[i]:index[neg(i)] for i in modes}
pre=10**44
def enc(k):return k[0]+32*k[1]+1024*k[2]
w=tuple(map(enc,vectors))
q=tuple(int(500*hd.q[i]) for i in vectors)
def coeff(d,W,K,p):
    if d==1:extra=hd.e1
    if d==2:
        j=tuple(sorted(hd.K[u]for u in W))
        extra=2*hd.sym(j)-(F(sum(j)-2*K,100)-F('.412'))
    if d==3:extra=F(-1,6)
    if d==4:extra=F()
    return 2*p+extra,p
def bins():
    tags=('G','P')
    def blank():return [[Counter()for l in range(d+1)] for d in range(4)]
    out={K:{i:blank()for i in tags}for K in target}
    counts=Counter()
    for W,size in reps():
        n=len(W)-1
        if not n:continue
        possible=set(hd.K[u]for u in W)&set(target)
        if not possible:continue
        p=slots(W)[0]
        hs=images(bytes(index[k]for k in W))
        assert len(hs)==size
        for K in possible:
            V=target[K]
            words=[h.replace(bytes([V]),b'',1)for h in hs if V in h]
            assert words
            counts[K,n]+=len(words)
            H=words[0]
            den=prod(hd.q[vectors[j]]for j in H)
            d=n-1
            weights=tuple(pre*n*n*fac(d)*x*x/den for x in coeff(n,W,K,p))
            G,P=out[K]['G'][d],out[K]['P'][d]
            for h in words:
                assert sum(w[i]for i in h)+w[V]==0
                mult=prod(fac(i)for i in Counter(h).values())
                g,b=(ceil(x/mult)for x in weights)
                L=sum(q[i]for i in h)
                for l in range(n):
                    a0,a1=G[l],P[l]
                    for t in combinations(h,l):
                        u=sum(w[i]for i in t)
                        f=L-sum(q[i]for i in t)
                        a0[u]+=f*g;a1[u]+=f*b
    for A in out.values():
        for y in A.values():
            for d,row in enumerate(y):
                for j,r in enumerate(row):
                    row[j]={i:F(v,500*pre*comb(d,j))for i,v in r.items()}
                assert all(sum(r.values())==row[0][0] for r in row)
    return out,counts
S=10**30
def root(x):
    n=isqrt(int(x*S*S))
    return n+(n*n<x*S*S)
def graph(B):
    @cache
    def pair(i,j,l,paired,flip):
        x=B[i][i-l if paired else l];y=B[j][j-l if paired else l]
        return sum((t*y.get(-z if flip else z,0)for z,t in x.items()),F())
    base=Counter()
    for l,w0,x,g,u,v in product(range(4),repeat=6):
        i,j,k,m=l+w0+x,l+g+u,w0+g+v,x+u+v
        if max(i,j,k,m)>3:continue
        num=fac(i)*fac(j)*fac(k)*fac(m)
        den=fac(l)*fac(w0)*fac(x)*fac(g)*fac(u)*fac(v)
        # Vertex signs +,-,+,- . Same-sign pairs 13 and 24 flip p.
        t=min(pair(i,j,l,True,False)*pair(k,m,v,True,False),
              pair(i,k,w0,False,True)*pair(j,m,u,False,True),
              pair(i,m,x,False,False)*pair(j,k,g,False,False))
        if t:base[w0+x+g+u]+=F(num*root(t),den*S)
    return [base[j]for j in range(7)]
def array(B):
    A=[Counter()for _ in range(94)]
    for d,row in enumerate(B):
        x=[max(m.values(),default=F()) for m in row]
        for n,u in enumerate(A):
            r=sum(comb(d,a)**2*fac(a)*perm(n,d-a)*x[d-a] for a in range(d+1))
            u[n+d]+=root(r)
            for a in range(1,min(n,d)+1):
                k=n+d-2*a
                u[k]+=comb(d,a)*root(perm(n,a)*perm(k,d-a)*x[a])
    return A
def fmt_up(x):
    with localcontext()as C:
        C.prec=25;C.rounding=ROUND_CEILING
        return str(Decimal(x.numerator)/Decimal(x.denominator))
def budget(B):
    M=array(B)
    R=graph(B)
    g=[fac(d)*row[0][0]for d,row in enumerate(B)]
    g2=sum(g)
    assert R[0]>=g2*g2
    E={2:g2,4:sum(R)}
    y=[root(v)for v in R]
    for p in range(3,33):
        nxt=[0]*(len(y)+3)
        for row,x in zip(M,y):
            for k,t in row.items():nxt[k]+=t*x
        y=nxt
        E[2*p]=F(sum(x*x for x in y),S**(2*(p-1)))
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    upper=lambda x:F(root(x),S)
    def push(m):
        x=E[m];b=E[2*m]
        return x+sig*upper(b-x*x)if x*x*(1+sig*sig)<=b else upper((1+sig*sig)*b)
    mu2=upper(push(2));mu4=upper(upper(push(4)))
    return dict(by=[fmt_up(z)for z in g],square=[fmt_up(z)for z in R],
                moments={str(p):fmt_up(x)for p,x in E.items()},
                L2=fmt_up(mu2),L4=fmt_up(mu4))
def calculate():
    D,C=bins()
    z={}
    for shell,data in D.items():
        line={tag:budget(x) for tag,x in data.items()}
        line['input_words']=[C[shell,d]for d in range(1,5)]
        print(shell,line['input_words'],{k:(line[k]['L2'],line[k]['L4']) for k in ('G','P')},flush=True)
        z[str(shell)]=line
    return z
if __name__=='__main__':
    data=calculate()
    p=place/'checked.json'
    if '--store'in sys.argv:
        with p.open('x')as t:json.dump(data,t,indent=1);t.write('\n')
    else:assert json.loads(p.read_bytes())==data
