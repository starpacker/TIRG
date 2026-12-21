"""Fisher transfer of signed residuals through six Wick orders."""
from lift_price import *
from collections import defaultdict
from itertools import product
from functools import cache
from math import factorial as fac,comb,isqrt
def root(x):
    return F(isqrt(x.numerator*10**72//x.denominator)+1,10**36) if x else F()
@cache
def rep(code):
    a=(code+32)%64-32
    b=((code-a)//64+32)%64-32
    d=(code-a-b*64)//4096
    return tuple(sorted(map(abs,(a,b,d))))
def mult(v):return 6*2**sum(int(bool(x))for x in v)//prod(fac(z)for z in Counter(v).values())
def variance(rows,maxd):
    @cache
    def price(a,b,l,flag):
        r=rows[a,l if flag else a-l]
        t=rows[b,l if flag else b-l]
        return sum(x*t[k]/mult(k)for k,x in r.items())
    p=Counter();count=0
    for a,x,y,z,t,b in product(range(maxd+1),repeat=6):
        cross=x+y+z+t
        if not cross:continue
        u,v,w,m=d=a+x+y,a+z+t,b+x+z,b+y+t
        if max(d)>maxd:continue
        coeff=F(prod(fac(j)for j in d),prod(fac(j)for j in (a,x,y,z,t,b)))
        values=[price(u,v,a,0)*price(w,m,b,0),price(u,w,x,1)*price(v,m,t,1),price(u,m,y,1)*price(v,w,z,1)]
        p[cross]+=coeff*root(min(values));count+=1
    return sum(p.values()),count
class Gradient:
    def __init__(self,degree):
        self.d=degree-1
        self.tables=[[Counter()for j in range(i+1)]for i in range(degree)]
        self.total=Counter()
    def push(self,H,amount,scale):
        if not amount:return
        d=len(H)
        tab=self.tables[d-1]
        q=c.q;w=c.w
        rate=c.rate(H)
        denom=scale*rate*fac(d-1)
        self.total[d-1,scale]+=amount
        subs=[(0,0,0)]
        for j in H[:-1]:
            tmp=[(i+1,r+q[j],s+w[j])for i,r,s in subs]
            subs.extend(tmp)
        z=[-((-amount*10**40)//(denom*comb(d-1,i)))for i in range(d)]
        for i,r,s in subs:
            tab[i][s]+=z[i]*(rate-r)
            if i:tab[d-i][s]+=z[d-i]*r
    def final(self):
        rows=defaultdict(Counter)
        for d,row in enumerate(self.tables):
            for j,z in enumerate(row):
                for code,t in z.items():
                    rows[d,j][rep(code)]+=F(t,10**40)
        energy=F()
        for (d,s),a in self.total.items():
            for j in range(d+1):
                assert F(a,s)<=fac(d)*sum(rows[d,j].values())<=F(a,s)+F('1e-20')
            energy+=F(a,s)
        v,g=variance(rows,self.d)
        self.rows=rows
        return energy,v,g
def run(extra=None,hook=None):
    G=Gradient(6)
    cols=space()
    def push(H,a,s):
        G.push(H,a,s)
        if hook is not None:hook(H,a,s)
    old=verify(cols,make(cols),inputs(),read('density_ladder/weights'),push)
    assert old==read('density_ladder/price')
    E,v,n=G.final()
    if extra is not None:extra.update(G.rows)
    fisher=F(read('density_current_check/checked')['mixed_terms']['fisher'])
    sigma=F(read('density_high/summary')['bands']['144']['sigma'])
    ans=root(fisher*(E+sigma*root(v)))
    l,u=map(F,old['center'])
    return dict(energy=above(E),variance=above(v),graphs=n,fisher=above(fisher),error=above(ans),
                physical=[floor(l-ans),above(u+ans)])
def encode(tables):
    return [[d,t,list(k),str(y)]for (d,t),a in tables.items()for k,y in a.items()]
if __name__=='__main__':
    rows={}
    record('fisher',run(rows))
    if '--write' in sys.argv:
        with (here/'bins.json').open('x',encoding='ascii')as fp:
            json.dump(encode(rows),fp,separators=(',',':'))
    else:assert encode(rows)==read('density_ladder/bins')
