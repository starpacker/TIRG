"""Independent physical U_f moment bounds in the frozen Stein coupling."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb,factorial as fac,ceil,prod
from itertools import product
from pathlib import Path
import json
assert __debug__
here=Path(__file__).resolve().parent
def read(name):return json.loads((here.parent/(name+'.json')).read_bytes())
table=read('feedback/flow_moments')
rad=read('stein_diss/block')
ext=read('stein_leg/terms')['transfer']
angles=read('stein_perp/checked')['bounds']
grad=read('stein_perp/weighted')
large=read('grad_y_ext/extend')
ball=[v for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9]
idx={v:i for i,v in enumerate(ball)}
S=list(range(len(ball)))
o=idx[0,0,0]
neg=[idx[tuple(-x for x in v)] for v in ball]
K=[9*sum(x*x for x in v) for v in ball]
q=[F('2.974')+k for k in K]
U={}
pairs=defaultdict(list)
for i,j in product(S,repeat=2):
    k=idx.get(tuple(a+b for a,b in zip(ball[i],ball[j])))
    u=F()
    if k is not None:
        # Unsymmetrized slot-by-slot application of the Gaussian coderivative.
        u=sum(F(K[l]-K[k],25)*q[l] for l in (i,j))/(2*(q[i]+q[j]+q[k]))
        pairs[k].append((i,j))
    U[i,j]=u
assert sum(map(len,pairs.values()))==7009
def up(x,n):
    assert x>=0 and n>=2
    unit=10**29
    z=ceil(x*unit**n)
    r=1<<((z.bit_length()+n-1)//n)
    l=0
    while r-l>1:
        m=(l+r)//2
        if m**n<z:l=m
        else:r=m
    return F(r,unit)
def fmt(x):
    n=ceil(x*10**18)
    return f"{n//10**18}.{n%10**18:018d}"
def square():
    dv=[sum(4*U[i,j]**2/q[j] for j in S)/q[i] for i in S]
    const=sum(dv)/2
    c2=up(sum(z*z for z in dv),2)
    words=set()
    for k in S:
        for a,b in pairs[k]:
            if a>b:continue
            for c,d in pairs[neg[k]]:
                if c<=d:words.add(tuple(sorted((a,b,c,d))))
    sq=F()
    for a,b,c,d in words:
        f=(U[a,b]*U[c,d]+U[a,c]*U[b,d]+U[a,d]*U[b,c])/3
        mult=24//prod(fac(v) for v in Counter((a,b,c,d)).values())
        sq+=mult*f*f/(q[a]*q[b]*q[c]*q[d])
    c4=up(sq,2)
    for z,ref in zip((const,0,c2,0,c4),table['gaussian_coef'],strict=True):
        assert z<=F(ref)<=z+F('2e-13')
    return const,c2,c4,len(words)
def norm(p,d):
    # Expand the one-dimensional Wick majorant in ordinary powers of t=G².
    a,b,c=d
    L=[a-b+3*c,b-6*c,c]
    poly=Counter({0:F(1)})
    for _ in range(p//2):
        tmp=Counter()
        for i,v in poly.items():
            for j,w in enumerate(L):tmp[i+j]+=v*w
        poly=tmp
    return up(sum(t*prod(range(1,2*i,2)) for i,t in poly.items()),p)
def moments(r):
    k=str(r)
    row=rad.get(k) or ext[k]
    x=[F(row['root']['upper'])**r,F(row['0']['upper'])/9]
    y=[9*x[1]]
    for a in range(2,r//2+1):
        if r<=14:
            v=angles[k]['steps'][str(a)]
            t=grad[k][str(a-1)]
        else:
            w=large[k]['steps'][str(a)]
            v,t=w['moment'],w['gradient']
        x.append(F(v['value']))
        y.append(F(t['bound']))
    return x,y
def linear(p,choice):
    k,z,r,j=choice
    assert 0<z<=9+k and j%2==0 and j>=4 and F(1,j)+F(1,r)<=F(1,p)
    row,col=Counter(),Counter()
    for t,items in pairs.items():
        for i,l in items:
            f=4*U[i,l]**2/(q[l]*(k+K[i] if i!=o else z))
            row[t]+=f
            col[i]+=f
    eig=[x[i] for i in S for x in (row,col)]
    assert sum(row.values())==sum(col.values())
    m=j//2
    gauss=up(min((j-1)**m*sum(v**m for v in eig),
                 prod(range(1,j,2))*max(eig)**(m-2)*sum(v*v for v in eig))/2,j)
    x,y=moments(r)
    ds=z**(r//2)*x[0]
    for a in range(1,r//2+1):
        last=y[a-1]+max(0,k-z)*min(y[a-1]/9,x[a])
        ds+=comb(r//2,a)*z**(r//2-a)*(81+k-z)**(a-1)*last
    return gauss,up(ds,r)

@cache
def normq(b):
    return max(sum(U[i,j]**2/((K[i]+b)*(K[j]+b)) for i,j in pairs[t]
                   if i!=o and j!=o) for t in S)
def quadratic(p):
    r=2*p
    x,y=moments(r)
    opts=[]
    for j in range(p//2+1):
        m,n=p//2-j,p//2
        t=F(m,m+n)
        a=min(x[j],y[j-1]/9) if j else x[j]
        opts.append(t**m*(1-t)**n*a)
    zero=up(min(opts),p)*2*max(abs(U[i,o]) for i in S)
    b=min(y[-1],y[0])
    w=min(x[-1],x[1])
    if r<=14:w=min(w,F(angles[str(r)]['new'])**r)
    z,t=min((up(normq(k),2)*up((81+k)**(p-1)*(b+k*w),p),k)
            for k in (0,9,27,54,81,150,300,800))
    return zero,z,t

def run():
    *d,n=square()
    result={}
    for p in (4,6,8,10,12):
        rec=table['cost'][str(p)]
        g=norm(p,d)
        l,w=linear(p,rec['choice'])
        a,b,k=quadratic(p)
        for val,name in zip([g,l*w,a+b,g+l*w+a+b],('gaussian','linear','quadratic','upper')):
            assert val<=F(rec[name])<val+F('1e-11'),(p,name,float(val),rec[name])
        result[p]=dict(gaussian=fmt(g),op=fmt(l),disp=fmt(w),linear=fmt(l*w),
            zero_cross=fmt(a),nonzero_pair=fmt(b),opt_kappa=k,total=fmt(g+l*w+a+b))
    return dict(quartets=n,wick=[fmt(x) for x in d],bounds=result)
if __name__=='__main__':print(json.dumps(run(),indent=2))
