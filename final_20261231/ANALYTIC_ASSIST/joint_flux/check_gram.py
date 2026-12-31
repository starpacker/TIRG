"""Finite algebra for R116_GRAM_ZH, no physical inputs."""
from fractions import Fraction as Q
from itertools import product


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def plus(x,y,c=1):
    return tuple(a+c*b for a,b in zip(x,y,strict=True))


def mv(a,x):
    return tuple(dot(row,x) for row in a)


def check(ok,name):
    if not ok:
        raise ArithmeticError(name)


def proj(x,n):
    return plus(x,n,-Q(dot(x,n),dot(n,n)))


count=0
for b,c,d,xi,eta,kappa in product((Q(-1),Q(1,3)),(Q(-4),Q(0),Q(2)),
                                    (Q(1),Q(-2)),(Q(0),Q(1)),(Q(-1),Q(1)),(Q(1),Q(7,5))):
    K=((0,-b,-c),(b,0,-d),(c,d,0))
    e=(1,0,0)
    n=plus(e,mv(K,e))
    y=(-b*xi-c*eta,xi,eta)
    x=plus(y,e,kappa)
    M=plus(x,mv(K,x),-1)
    v=plus(M,plus(e,mv(K,e),-1),-kappa)
    check(dot(n,y)==0 and dot(n,x)==kappa,'graph normal')
    check(dot(x,x)==dot(x,M) and dot(y,y)==dot(y,v),'translated spheres')
    check(proj(v,n)==proj(plus(M,e,-2*kappa),n),'projected residual')
    for f in ((1,2,3),(0,-1,0)):
        check(dot(plus(f,mv(K,f)),x)==dot(f,M),'adjoint sign')
        dx=plus(f,e,-dot(f,n))
        check(dot(n,dx)==0 and plus(dx,e,dot(f,n))==f,'implicit q correction')
        # The full constrained sphere has the same projected centre as the
        # shifted graph sphere, and the same squared radius.
        centre=plus(tuple(m/2 for m in M),n,
                    (kappa-dot(n,M)/2)/dot(n,n))
        check(centre==plus(tuple(m/2 for m in proj(v,n)),e,kappa),'centre')
        check(dot(M,M)/4-(kappa-dot(n,M)/2)**2/dot(n,n)==dot(proj(v,n),proj(v,n))/4,
              'radius')
        count+=1
print(f'PASS: {count} rational graph projections, translated centres/radii, directed signs.')
