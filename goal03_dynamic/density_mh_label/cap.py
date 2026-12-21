"""Clip bounds for the signed T4 trial in the passive measure, no field samples."""
import os,sys,math,json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path[:0]=[str(root/'goal03r3/weakdual'),str(root/'goal03r4_next/tangent_source')]
import trialprice,diagram
from mpmath import iv
from mpmath.libmp import to_rational
assert Path(diagram.__file__).resolve()==root/'goal03r4_next/tangent_source/diagram.py'
iv.dps=46
R=iv.mpf
def rr(x):
    f=F(x)
    return R(f.numerator)/f.denominator
def up(x,d=14):
    f=F(*to_rational(x._mpi_[1]))
    n=math.ceil(f*10**d)
    return f'{n//10**d}.{n%10**d:0{d}d}'
Z=R('.62632568')
def low(count,K,q,D):
    y=R('-1.6')
    g=1-R('.03138')/2
    f=g*(1+y+y*y/2)+y**3/6+y**4/24
    d=g*(1+y)+y*y/2+y**3/6
    c=(g+y+y*y/2)/2-(1+y)**2/6
    assert c>0
    floor=f-d*d/(4*c)
    assert floor>R('.25968')
    s=2290
    t=R(1)
    A=6*(R('.3')+t)**2-iv.log(Z)
    for k,n in count.items():
        a=R('1.6')+K[k]
        w=a+2*t+2*s*D[k]
        assert w>0
        A+=n*(s*D[k]/q[k]+iv.log(a/w)/2)
    return 2*iv.exp((A-s*(floor-R('.25')))/2-1)/s

def constants():
    count,K,q,link,key,rows=trialprice.coefficients()
    from collections import Counter
    zero=(0,0,0)
    assert sum(count.values())==123
    for i0 in range(48,64):
        A,W,D=rows[i0]
        ell=A
        ca=Counter()
        T=R(0)
        for (i,j,k),n in link.items():
            v=W[key(i,j,k)]
            assert v>=0
            if k==zero:
                ell-=3*n*v/q[i]
                if i!=zero:assert 3*v<R('.03136')
            T+=n*v*v/(q[i]*q[j]*q[k])
            if zero not in (i,j,k):
                ca[i]+=n*v*v/math.prod(K[s]+R('1.6') for s in (i,j,k))
        z=A*A/q[zero]+6*T
        V=sum(ca.values())
        assert 0<z<R('.049') and 0<ell<R('.24005')
        assert 0<W[zero,zero,zero]<R('.01035')
        assert 6*V<R('.004885')
        assert all(hi/count[i]<V*R('.119')**2 for i,hi in ca.items())
        assert all(R('-.006')<d<0 for d in D.values())
        assert -sum(D[k]*n/q[k] for k,n in count.items())<R('.008')
        if i0==48:
            assert z<R('.03138') and ell<R('.16801') and W[zero,zero,zero]<R('.008755')
    return count,K,low(count,K,q,rows[48][2])

def negative(count,K):
    # For x<0 bound F(x,z) below as in low(), now with z=.049.
    y=R('-1.6')
    g=1-R('.049')/2
    f=g*(1+y+y*y/2)+y**3/6+y**4/24
    d=g*(1+y)+y*y/2+y**3/6
    c=(g+y+y*y/2)/2-(1+y)**2/6
    assert c>0 and f-d*d/(4*c)>R('.25')
    # d >= -.006 ||X||^2, positive overshoot of -w above 8.
    s=R(100)
    return 2*iv.exp(6*(R('.3')+s*R('.006'))**2/2-1-4*s)/s/iv.sqrt(Z)

def odd30(count,K):
    # Each (j,l,k) has its own radial tilt, always for a nonnegative integral.
    charges={}
    for h in (2,3,4,5,6,7,8):
        t=R(h)/4
        a={k:K[k]+R('1.6') for k in K}
        w={k:q+2*t for k,q in a.items()}
        cost=iv.exp(6*(R('.3')+t)**2)/Z
        for k,n in count.items():
            cost*=iv.sqrt((a[k]/w[k])**n)
        trace={l:sum(n*(2/w[k])**l for k,n in count.items() if K[k])/2
               for l in range(1,31)}
        x=[R(1)]
        for m in range(2,92,2):x.append((m-1)*x[-1]/(R('1.6')+2*t))
        for j in range(0,31,2):
            # Old diagram weights .118. At most j vertices are charged.
            U=rr(diagram.price(j))*R('.004885')**(j//2)*(R(119)/118)**j
            U*=(R('82.6')/(R('82.6')+2*t))**(3*j//2)
            p=[U]
            for l in range(1,31-j):
                p.append(sum((trace[i]+(3*j//2)*(2/(R('10.6')+2*t))**i)
                             *p[l-i] for i in range(1,l+1))/l)
            for l in range(31-j):
                r=cost*p[l]*math.factorial(l)
                for k in range(31-j-l):
                    key=j,l,k
                    s=(r*x[(30-j)//2+k]).b
                    charges[key]=s if key not in charges else min(charges[key],s)
    def moment(L,C):
        e,c=R(L),R(C)
        b=R('.03136')
        return sum(math.comb(30,j)*math.comb(30-j,l)*math.comb(30-j-l,k)*
                   e**(30-j-l-k)*c**k*b**l*v for (j,l,k),v in charges.items())
    return moment('.16801','.008755'),moment('.24005','.01035')

def ratio(h):
    # Sup of (P(y)-h)/y^15 over y>0. Derivative numerator strictly decreasing.
    def f(y):
        return 15*(h-F('1.009'))-sum((15-j)*y**j/math.factorial(j) for j in range(1,5))
    a,b=F(1),F(10)
    assert f(a)>0>f(b)
    for _ in range(80):
        m=(a+b)/2
        if f(m)>0:a=m
        else:b=m
    return rr((F('1.009')-h+sum(b**j/math.factorial(j) for j in range(1,5)))/a**15)
def certificate():
    count,K,small=constants()
    first,whole=odd30(count,K)
    neg=negative(count,K)
    assert neg<R('1.e-170')
    high=ratio(12)*iv.sqrt(first)
    hz=iv.sqrt(small**2+high**2)
    return dict(scope="T4, n=48..63, L2(pi)",low48=up(small),high48=up(high),
                clipped48=up(hz),moment30_first=up(first),moment30_whole=up(whole),
                symmetric={str(h):up(iv.sqrt(neg**2+whole*ratio(h)**2)) for h in (8,9,10,12)})
if __name__=='__main__':
    assert __debug__
    d=certificate()
    print(json.dumps(d,indent=2))
    p=here/'cap.json'
    if sys.argv[1:]==['--write']:
        with p.open('x',encoding='ascii') as f:json.dump(d,f,indent=2);f.write('\n')
    else:assert d==json.loads(p.read_text('ascii'))
