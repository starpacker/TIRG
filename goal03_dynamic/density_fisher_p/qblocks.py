"""Price an oriented fourth moment from the full and camera-averaged bin tables."""
from pathlib import Path
from math import isqrt,factorial as fac,comb,perm,ceil
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import sys,json
here=Path(__file__).resolve().parent
def read(file):return json.loads((here.parent/('density_'+file+'.json')).read_bytes())
def up(z):
    q=10**36
    t=isqrt((z*q*q)//1)
    return F(t+(t*t<z*q*q),q)
def fmt(v):
    y=ceil(v*10**25)
    return str(y//10**25)+'.'+str(y%10**25).zfill(25)
def data():
    a=read('history_shell/bins')
    b=read('hodge_product/bins')
    assert a['scale']==b['scale']
    V={}
    def fix(v,w):
        def cell(d,i,z):
            t={}
            for x,g,c in z:
                V[tuple(x)]=c
                t[tuple(x)]=F(g,c*comb(d,i)*w*a['scale']**2)
            return t
        return [[cell(d,j,r)for j,r in enumerate(row)]for d,row in enumerate(v)]
    B=fix(a['bins'],12);H=fix(b['bins'],1)
    C=[]
    for d,row in enumerate(B):
        C.append([])
        for i,c in enumerate(row):
            m=B[d][0].get((0,0,0),F())
            C[-1].append({k:min(v*min(max(V[k]//2,1),12),H[d][i][k],m/(2 if any(k)else 1))for k,v in c.items()})
    return B,C,V
def fourth(B,C,V):
    @lru_cache(None)
    def dot(i,j,t,same):
        k,l=(i-t,j-t) if same else (t,t)
        return sum(V[x]*min(v*C[j][l][x],C[i][k][x]*B[j][l][x]) for x,v in B[i][k].items()if x in B[j][l])
    q=len(B)-1
    y=[F()]*(2*q+1)
    for l,w,x,g,u,v in product(range(q+1),repeat=6):
        i,j,k,m=l+w+x,l+g+u,w+g+v,x+u+v
        if max(i,j,k,m)>q:continue
        t=fac(i)*fac(j)*fac(k)*fac(m)//(fac(l)*fac(w)*fac(x)*fac(g)*fac(u)*fac(v))
        a=min(dot(i,j,l,True)*dot(k,m,v,True),dot(i,k,w,False)*dot(j,m,u,False),dot(i,m,x,False)*dot(j,k,g,False))
        y[w+x+g+u]+=t*up(a)
    return y
def transfer(B,C,v,back=False):
    y=[F()]*(len(v)-(len(B)-1) if back else len(v)+len(B)-1)
    def add(n,m,price):
        if back:y[n]+=price*v[m]
        else:y[m]+=price*v[n]
    for d,row in enumerate(C):
        r=[min(max(t.values(),default=F()),B[d][0].get((0,0,0),F())) for t in row]
        for n in range(len(y)if back else len(v)):
            w=sum(comb(d,a)**2*fac(a)*perm(n,d-a)*r[d-a]for a in range(d+1))
            add(n,n+d,up(w))
            for a in range(1,min(n,d)+1):
                m=n+d-2*a
                add(n,m,comb(d,a)*up(perm(n,a)*perm(m,d-a)*r[a]))
    return y
def price():
    from measure import center,lift
    B,C,V=data()
    sig=F(read('mark_center/mass_checked')['sigma'])
    y=fourth(B,C,V)
    t=[up(a)for a in y]
    g4=sum(y);u=transfer(B,C,t);w=transfer(B,C,u)
    g8=sum(a*a for a in w)
    # For the scalar |X|^4 the last multiplication uses the transpose.
    L=len(t)+2*(len(B)-1)
    v=transfer(B,C,u+[F()]*(2*(len(B)-1)),True)
    assert len(v)==L
    mu4=g4+sig*up(g8)
    alt=lift(v,g4,g8)
    return dict(layers=list(map(fmt,y)),g4=fmt(g4),g8=fmt(g8),L4=fmt(up(up(mu4))),
                low=list(map(fmt,v[:5])),center=list(map(fmt,center())),
                best=fmt(up(up(min(alt,mu4)))))
if __name__=='__main__':
    v=price()
    print(json.dumps(v,indent=1))
    path=here/'qblocks.json'
    if '--store'in sys.argv:
        with path.open('x')as fp:json.dump(v,fp,indent=1);fp.write('\n')
    else:assert v==json.loads(path.read_bytes())
