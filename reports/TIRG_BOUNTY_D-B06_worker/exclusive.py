"""Rational checks on a finite detector example. No physics samples."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
D=defaultdict(Q)
for s,e,r,n,j in product([-1,1],repeat=5):
    # S=r, latent asymmetric in both signs, independent centered exclusive noise n
    y=s*j*(2+e)+n
    D[r,y,s,e]+=Q((3+r*e)*(2+j),192)
assert sum(D.values())==1
def E(f):return sum(p*f(*k) for k,p in D.items())
def av(r,y=None,plus=False):
    pr=lambda i,v,s,e:(r==i and (y is None or y==v) and (not plus or s>0))
    den=E(pr)
    return lambda f:E(lambda *k:pr(*k)*f(*k))/den
p2=Jx=Jp=gap=l1=l2=lp=0
rest=[0,0,0]
for r in (-1,1):
    t=av(r)
    g=t(lambda i,y,s,e:s*y)
    h=t(lambda i,y,s,e:s*e*y)
    c=t(lambda i,y,s,e:y*y)
    v=t(lambda i,y,s,e:e)
    assert c>=g*g+1
    L=v*v+(h-v*g)**2/(c-g*g)
    assert L==h*h/c+(v-g*h/c)**2/(1-g*g/c)
    lp+=L/2
    l1+=g*g/c/2
    l2+=h*h/c/2
    for y in sorted({y for i,y,s,e in D if i==r}):
        a=av(r,y)
        u=a(lambda i,y,s,e:s)
        w=a(lambda i,y,s,e:s*e)
        z=a(lambda i,y,s,e:e)
        p=E(lambda i,j,s,e:i==r and j==y)
        assert abs(u)<1
        pos=av(r,y,True)(lambda i,y,s,e:e)
        assert (1+u)*pos==z+w
        p2+=p*u*u
        Jx+=p*w*w
        Jp+=p*(1+u)*pos**2
        gap+=p*(z-u*w)**2/(1-u*u)
        rest[0]+=p*(u-y*g/c)**2
        rest[1]+=p*(w-y*h/c)**2
        rest[2]+=p*(1+u)*(pos-v-(h-v*g)*(y-g)/(c-g*g))**2
assert Jp==Jx+gap and gap>0
assert rest==[p2-l1,Jx-l2,Jp-lp]
print('exact test fixture p^2 Jx^2 J+^2 difference',p2,Jx,Jp,gap)
print('linear costs',l1,l2,lp)
print('orthogonal residuals',*rest)
for a,b,t,C in product([Q(-2),Q(1,3),Q(7,4)],repeat=4):
    assert -a*C+b*C+(1-t)*b*C*C==-(a-b*(1+(1-t)*C))*C
print('PASS symmetry, positive-arm rank-one bridge, projection residuals, covariance drift')
