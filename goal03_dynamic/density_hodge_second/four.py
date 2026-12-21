"""Full vector/matrix moment bounds, not one coordinate at a time."""
from forms import *
from functools import cache
from math import perm
def load(tag):
    p=read('density_hodge_second/bins')
    d=p[tag]
    norm=F(d['total'])
    B=[[{tuple(x):F(n,m*p['scale']) for x,n,m in row}for row in group]for group in d['bins']]
    N={tuple(x):m for group in d['bins']for row in group for x,n,m in row}
    return norm,B,N
def fourth(B,N):
    t=len(B)-1
    @cache
    def dot(i,j,l,paired):
        a,b=B[i][i-l if paired else l],B[j][j-l if paired else l]
        return sum((x*b.get(z,0)*N[z] for z,x in a.items()),F())
    y=Counter()
    for l,w,x,g,u,v in product(range(t+1),repeat=6):
        i,j,k,m=l+w+x,l+g+u,w+g+v,x+u+v
        if max(i,j,k,m)>t:continue
        p=fac(i)*fac(j)*fac(k)*fac(m)//(fac(l)*fac(w)*fac(x)*fac(g)*fac(u)*fac(v))
        val=min(dot(i,j,l,True)*dot(k,m,v,True),dot(i,k,w,False)*dot(j,m,u,False),
                dot(i,m,x,False)*dot(j,k,g,False))
        y[w+x+g+u]+=p*ur(val)
    return [y[i] for i in range(2*t+1)]
def transfer(B,v):
    t=len(B)-1
    y=[F()for _ in range(len(v)+t)]
    for d,level in enumerate(B):
        r=[max(b.values(),default=F())for b in level]
        for n,x in enumerate(v):
            if not x:continue
            z=sum(comb(d,a)**2*fac(a)*perm(n,d-a)*r[d-a]for a in range(d+1))
            y[n+d]+=x*ur(z)
            for a in range(1,min(n,d)+1):
                m=n+d-2*a
                y[m]+=x*comb(d,a)*ur(perm(n,a)*perm(m,d-a)*r[a])
    return y
def evaluate(tag):
    g2,B,N=load(tag)
    layer=fourth(B,N)
    assert layer[0]>=g2*g2
    var=sum(layer[1:])
    g4=sum(layer)
    g8v=transfer(B,transfer(B,[ur(x)for x in layer]))
    g8=sum(x*x for x in g8v)
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    mu2=g2+sig*ur(var)
    mu4=g4+sig*ur(g8)
    return dict(gaussian2=fmt(g2),by_norm_square=[fmt(z)for z in layer],
                gaussian4=fmt(g4),gaussian8=fmt(g8),variance=fmt(var),
                mu2=fmt(mu2),mu4=fmt(mu4),L2=fmt(ur(mu2)),L4=fmt(ur(ur(mu4))))
if __name__=='__main__':
    data={tag:evaluate(tag) for tag in 'PK'}
    print(json.dumps(data,indent=1))
    p=here/'checked.json'
    if '--store' in sys.argv:
        with p.open('x')as t:json.dump(data,t,indent=1);t.write('\n')
    else:assert data==json.loads(p.read_bytes())
