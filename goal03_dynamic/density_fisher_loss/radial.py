"""Physical weighted Fisher prices for a(Y)=s,s^2. All decisions fixed from supplied inputs."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil,comb,prod,factorial as fac
from itertools import permutations,product
from functools import cache
from collections import Counter
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_static'))
import visible as v
def read(x):return json.loads((here.parent/('density_'+x+'.json')).read_bytes())
def root(x,n=2):
    assert x>=0 and n>0
    u=10**30
    x=x*u**n
    a,b=0,1
    while b**n<x:b*=2
    while a+1<b:
        m=(a+b)//2
        if m**n<x:a=m
        else:b=m
    return F(b,u)
def text(x):
    u=10**23;a=ceil(u*x)
    return str(a//u)+'.'+str(a%u).zfill(23)
def check(cam):
    H=[v.modes[i]for i in ('adc'if cam=='A'else 'ade')]
    obs=set(H+[v.neg(i)for i in H])
    assert sum(1/v.q[j]for j in obs)<F('.31')
    z=[]
    for k in H:
        pol=v.defect(k,-1)
        assert pol[k,]<0 and F(read('odd_center/center')[str(v.K[k])]['linear'])<F('.003')
        z.extend(abs(u)for t,u in pol.items()if len(t)==2 and set(t)<=obs)
    assert (cam=='A'and not z) or (cam=='B' and len(z)==3 and 4*sum(z)**2<=F('.43')**2*6**3)
    assert F(3,2)*F('.43')**2+F('.31')/2+F('.006')<F('.575')
    return H
def gm(n):
    r=[2/v.q[v.modes[i]]for i in 'adc']
    return fac(n)*sum(r[0]**i*r[1]**j*r[2]**(n-i-j) for i in range(n+1)for j in range(n-i+1))
def patterns(H):
    cnt=Counter()
    for p in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            same=[]
            for h in H:
                u=tuple(h[p[i]]*signs[i]for i in range(3))
                same.append(u==h or u==v.neg(h))
            cnt[tuple(same)]+=1
    assert sum(cnt.values())==48 and len(set(v.K[h]for h in H))==3
    return cnt
def gram(n,cnt):
    rows={(a,b,n-a-b):fac(n)*prod((2/v.q[v.modes[k]])**e for k,e in zip('adc',(a,b,n-a-b)))for a in range(n+1)for b in range(n+1-a)}
    return sum(x*y*sum(m*prod(comb(i+j,i)for i,j,t in zip(a,b,g)if t)for g,m in cnt.items())for a,x in rows.items()for b,y in rows.items())/48
def projection(H,prior):
    cen=sum(2/v.q[i]for i in H)
    lag=v.Counter()
    def word(A):return v.canon(bytes(v.idx[i]for i in A))
    lag[b'']=gm(2)
    for i in H:
        lag[word([i,v.neg(i)])]+=4*cen+8/v.q[i]
        for j in H:
            lag[word([i,v.neg(i),j,v.neg(j)])]+=4
    d=v.solve(lag,prior)
    assert F(d['lower'])>0
    return d
def one(cam,prior):
    H=check(cam)
    d=projection(H,prior)
    sig=F(read('mark_center/mass_checked')['sigma'])
    cnt=patterns(H)
    @cache
    def mu(n):
        if n==1:return F(read('hist_static/visible')[cam]['norm']['upper'])
        if n==2:return F(d['upper'])
        return gm(n)+sig*root(gram(n,cnt)-gm(n)**2)
    pars=read('fisher_p/checked')
    M=pars['matrix'][cam]
    s=read('fisher_id/budget')[cam]
    norms=pars['norm']
    L=F(norms['Z'])
    G=root(F(M['minus']['fourth']),4)+2*F(norms['P4'])+F(norms['Q4'])
    D=F(M['plus']['fourth'])
    V=F(s['plus']['V_upper'])
    a6=F(read('hist_increment/step')[cam+'1']['mu6'])
    # Exact Gaussian conditional drift cost comparison via visible weighted regression.
    Y=read('hist_static/visible')[cam]
    debit=F(Y['plus']['lower'])**2
    out={}
    for m in (1,2):
        C=root(D*mu(2*m))
        if m==1:
            b=F(s['plus']['A2_upper'])
            assert b*b<D and mu(m)*mu(m)*D>b*b*mu(2*m)
            C=min(C,mu(1)*b+root((D-b*b)*(mu(2)-F(Y['norm']['lower'])**2)))
            C-=debit
        # Hölder (4,4,2) for explicit polynomials, (6,2,3) for Z.
        q=F('11.974')
        gain=2*m*L*root(mu(6*m-3),6)*root(16*a6,3)
        point=(F(12) if m==1 else 64/q)
        poly=2*m*G*root(mu(4*m-2),4)*2*root(D)
        if m==1:poly=min(poly,G*G*root(D)/q)
        factor=point*V+poly+gain
        # Pointwise price at t=.016 and integrated or triangular average.
        out[str(m)]=dict(start=text(C/4),visible=text(point*V),poly=text(poly),rough=text(gain),
                         end=text(C/4+factor/250),average=text(C/4+factor/500),
                         triangular=text(C/4+factor/750))
    return dict(fourth=d,prices=out)
if __name__=='__main__':
    assert __debug__
    p=here/'prices.json'
    old=read('fisher_loss/radial')
    obj={cam:one(cam,old[cam]['fourth']['trial'] if old else None) for cam in 'AB'}
    print(json.dumps({c:d['prices']for c,d in obj.items()},indent=1))
    if '--store'in sys.argv:
        with p.open('x')as fp:json.dump(obj,fp,indent=1);fp.write('\n')
    else:assert obj==json.loads(p.read_bytes())
