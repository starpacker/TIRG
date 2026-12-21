"""Bound radial and weighted displacements using column-weighted noise."""
from price import *
import sys
sys.path.insert(0,str(here.parent/'stein'))
from noise import hermite
from itertools import product
from math import factorial
import numpy as np

def read(path):return json.loads((here/path).read_bytes())
table=read('gram.json')
stats=read('../stein/noise.json')['bounds']
def powrat(x,n,p):
    y=ceil(float(x)**(n/p)*10**18)
    while y**p*x.denominator**n<x.numerator**n*10**(18*p):y+=1
    return F(y,10**18)
@lru_cache(None)
def weighted(p,t):
    weights=[1+(p-2)*powrat(1/(1+t*k),p-2,p) for k in table['shells']]
    w=[int(v*10**18) for v in weights]
    assert all(F(i,10**18)==v and v<=p-1 for i,v in zip(w,weights))
    a=[]
    for d,G in enumerate(table['gram']):
        val=sum(sum(c*x for c,x in zip(row,w))*y0 for row,y0 in zip(G,w))
        a.append(root(F(val,10**36*factorial(d)*table['scale']**4)))
    norm=root(hermite(a,p//2)[-1],p)
    error=root(F(p-1))*F(stats[str(p)]['error'])
    return min((norm+error)**2/F('1.539')**2,(p-1)*F(stats[str(p)]['N'])**2)
def certify(p,key,t,H,beta,e,bound=weighted):
    C=bound(p,t)
    exc0=F('.1944')*exc(p,H)/beta
    cost=C+exc0
    lam=1-F('.03058')*H-F('.0486')/(1-beta)+(1-e)/81-(H/50)**2/(1-e)
    assert 0<e<1 and lam>=e*t
    if key=='root':
        val=(R+root(R**2+4*e*cost))/(2*e)
    else:
        eps=F(key)
        assert t*eps<1
        a=(e-eps*lam)/(1-eps*t)
        b=(lam-e*t)/(1-eps*t)
        assert a>0 and b>0
        val=maximum(p,a,cost)/b
    return dict(upper=out(val),noise2=out(C),tail2=out(exc0),t=str(t),H=str(H),
                beta=str(beta),eta=str(e),lam=str(lam))

@lru_cache(None)
def mesh():
    return np.meshgrid(np.arange(48,87)/4,np.arange(1,9)/20,np.arange(1,100)/100,indexing='ij')
def row(p,bound=weighted):
    H,b,e=mesh()
    ex=np.array([float(exc(p,F(i,4))) for i in range(48,87)])[:,None,None]
    tail=.1944*ex/b
    lam=1-.03058*H-.0486/(1-b)+(1-e)/81-(H/50)**2/(1-e)
    best={}
    r=float(R)
    def record(key,cost,t):
        ix=np.unravel_index(np.argmin(cost),cost.shape)
        v=cost[ix]
        if v<best.get(key,[1e100])[0]:
            best[key]=(v,t,F(int(ix[0]+48),4),F(int(ix[1]+1),20),F(int(ix[2]+1),100))
    for t in map(lambda a:F(a,100),[0,4,8,12,16,20,25,30,35,40,45,50,60,70,80,90,100,120,150,180,220,300,400]):
        C=float(bound(p,t))+tail
        f=float(t)
        keep=lam>e*f+1e-7
        val=(r+np.sqrt(r*r+4*e*C))/(2*e)
        record('root',np.where(keep,val,np.inf),t)
        for eps in (F(),F('.1'),F(1)):
            if t*eps>=1:continue
            g=float(eps)
            a=(e-g*lam)/(1-g*f)
            b1=(lam-e*f)/(1-g*f)
            ok=keep & (a>1e-7)
            a=np.where(ok,a,1.)
            b1=np.where(ok,b1,1.)
            x=((p-1)*r+np.sqrt(((p-1)*r)**2+4*p*(p-2)*a*C))/(2*p*a)
            val=x**(p-2)*(2*C+r*x)/p/b1
            record(str(eps),np.where(ok,val,np.inf),t)
    return {k:certify(p,k,*v[1:],bound=bound) for k,v in best.items()}
def run():
    return {p:row(p) for p in range(2,15,2)}
if __name__=='__main__':print(json.dumps(run(),indent=2))
