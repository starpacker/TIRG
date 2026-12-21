"""Independent ordered Fourier and contraction-submultiset check of each input."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt,prod,comb,factorial
import center
import linear
kk={p:9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3)if sum(i*i for i in p)<=9}
q={p:F('2.974')+k for p,k in kk.items()}
ix={p:i for i,p in enumerate(kk)}
shift=F('1.974')-(F('.824')**2+sum(1/z for z in q.values()))/2
def inputs(t,O,s,mode,a):
    isot=Counter()
    isot[(t,)]+=shift
    for i in kk:
        j=tuple(x-y for x,y in zip(t,i))
        if j in kk:
            h=tuple(sorted((i,j)))
            d=-F(18,100)*sum(x*y for x,y in zip(i,j))-F(412,1000)
            u=((kk[i]-kk[t])*q[i]+(kk[j]-kk[t])*q[j])/(50*(q[i]+q[j]+q[t]))
            if mode=='noJ' and set(h)<=O:isot[h]+=d-u
            else:isot[h]+=d+(s-1)*u
        for k in kk:
            l=tuple(x-y for x,y in zip(j,k))
            if l in kk:isot[tuple(sorted((i,k,l)))]-=F(1,6)
    if mode=='all':
        isot=Counter({h:b for h,b in isot.items() if not set(h)<=O})
        if a:isot[t,]=a
    out=Counter();mass=F()
    for h,b in isot.items():
        w=b*b/prod(q[i]for i in h)
        parts=Counter(ix[i] for i in h)
        mass+=w*prod(factorial(n) for n in parts.values())
        x=w*10**18
        root=isqrt(x.numerator//x.denominator)
        coefficient=(1 if b>=0 else -1)*(root+int(root*root<x))
        for counts in product(*(range(n+1) for n in parts.values())):
            I=tuple(i for i,r in zip(parts,counts) for _ in range(r))
            H=tuple(i for i,r in zip(parts,counts) for _ in range(parts[i]-r))
            out[I,H,coefficient]+=prod(comb(n,r)for n,r in zip(parts.values(),counts))
    return out,mass
def check(c,s,mode,a,row):
    axes=[(1,0,0),(1,1,0),{'A':(1,2,0),'B':(2,1,0)}[c]]
    assert axes==center.axes(c)
    O=set(axes)|{tuple(-v for v in k) for k in axes}
    m=F();n=0
    for t in axes:
        D=center.layer(t,s,{ix[x]for x in O},mode,a)
        actual=Counter((I,H,x)for I,v in D.items()for H,x in v)
        expected,z=inputs(t,O,s,mode,a)
        assert actual==expected
        n+=sum(actual.values())
        m+=z
    assert m*m<=F(row['ranks']['0'])
    assert F(row['ranks']['0'])-m*m<F('1e-6')
    print(c,s,mode,str(a),'checked tags',n,'half E_gamma|G|^2',float(m),flush=True)
if __name__=='__main__':
    c0=center.json.loads((center.base/'center.json').read_bytes())
    c1=center.json.loads((center.base/'linear.json').read_bytes())
    assert [linear.a(s) for s in (1,-1)]==[F(17,40),F(23,40)]
    for c in 'AB':
        for s,k in [(1,'plus'),(-1,'minus')]:
            check(c,s,'all',F(),c0[c+'_all'][k])
            check(c,s,'all',linear.a(s),c1[c][k])
            if c=='B':check(c,s,'noJ',F(),c0[c+'_noJ'][k])
