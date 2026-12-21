"""Finite-exposure curl control by two-sided separation and time translation."""
from fractions import Fraction as F
from math import ceil,comb,factorial as fac,isqrt,prod
from functools import cache
from collections import Counter
from pathlib import Path
from itertools import product
import json

assert __debug__
here=Path(__file__).resolve().parent
def load(k):
    return json.loads((here.parent/(k+'.json')).read_bytes())
def cut(x):
    assert isinstance(x,(F,int))
    return F(ceil(x*10**22),10**22)
def text(x):
    assert isinstance(x,(F,int)) and x>=0
    t=ceil(x*10**18)
    return f'{t//10**18}.{t%10**18:018d}'
def root(x,n=2):
    assert isinstance(x,(F,int)) and x>=0 and n>=2
    if not x:return F()
    u=10**21
    a=ceil(x*u**n)
    l,h=0,1<<((a.bit_length()+n-1)//n)
    while h-l>1:
        m=(l+h)//2
        if m**n>=a:h=m
        else:l=m
    return F(h,u)

h=F(1,250)
W=((6,-4,1),(-4,1,0),(1,0,0))
old=load('a_global/checked')
raw=load('free_mean/prices')
fourth=load('free_mean/direct')['fourth']
force=load('strong_score/force')
visible=load('vis_flow/visible')['shell']
tau=F(load('local_residual/paired')['norm_upper'])
quartic=load('paired_caps/moments')
joint=load('finite_curl/moments')
pairs=load('b_floor/checked')['pairs']
eps=F('1e-22')
K=(9,18,45)
q=tuple(k+F('2.974') for k in K)
dim=(6,12,24)
# Real time L^p bounds for each single leg or derivative.
velocity={2:F('1.171432'),4:F('1045.700'),6:F('2320003')}
for p in (4,6):assert velocity[p]>=F(load('b_floor/checked')['flow'][str(p)]['H'])
assert velocity[2]>=F(load('channel/rescale')['full']['upper'])
A={('J',None):{p:root(x,p) for p,x in velocity.items()}}
for i,k0 in enumerate(K):
    k=str(k0)
    A['X',i]={p:root(F(raw['moments'][k][str(p)][0]),p) for p in (2,6,8,12,14)}
    A['X',i][4]=root(F(fourth['adc'[i]][0]),4)
    A['D',i]={2:F(raw['force_rms'][k][0])}
    A['D',i].update({p:root(F(force['high'][k][str(p)][0]),p) for p in (3,4)})
    A['D',i][4]=min(A['D',i][4],root(F(quartic['4'+'adc'[i]+'0']['upper']),4))
    A['pair',i]={p: F(pairs[str(2*p)][i]) for p in (2,3,4)}
    A['J',i]={p:root(v/(dim[i]*2**(p//2-1)),p) for p,v in velocity.items()}
    if i<2:
        A['U',i]={p:F(old['velocity_U'][str(p)][i]) for p in (4,6)}
        A['U',i][2]=root(F(visible[k]['upper'])/dim[i])
        A['T',i]={2:root(tau*tau/dim[i])}
        A['R',i]={6:F(old['row'][i])}
for name,r in joint.items():
    if name[0]=='3':
        A['joint',name[1:3]]={3:root(F(r['upper']),3)}

# Exponents are exact multiples of 1/168. No independence between legs.
scale=168
@cache
def norms(tags):
    if not tags:return {0:F(1)}
    # Only marked simultaneous pairs are eligible for joint moments.
    if tags[0][0]=='compound':
        code=tags[0][1]
        x,y=('adc'.index(i) for i in code)
        a=(('D',x),('X',y))+tags[1:]
        b=(('joint',code),)+tags[1:]
        left=norms(a).copy()
        for i,v in norms(b).items():left[i]=min(left.get(i,v),v)
        return left
    out={}
    for p,a in A[tags[0]].items():
        assert scale%p==0
        for k,b in norms(tags[1:]).items():
            i=scale//p+k
            if i<=scale:
                v=cut(a*b)
                out[i]=min(out.get(i,v),v)
    return out
def envelope(tab):
    best=None
    out=[]
    for i in range(scale+1):
        if i in tab:best=tab[i] if best is None else min(best,tab[i])
        out.append(best)
    return out
@cache
def plain(tags):return envelope(norms(tags))
def fields(ix):return tuple(('X',a) for a in ix)
def paired(ix):
    if len(ix)==2 and ix[0]!=ix[1]:
        return (('pair',3-sum(ix)),)
    return fields(ix)
def compound(d,ix):
    if len(ix)==1:return (('compound','adc'[d]+'adc'[ix[0]]),)
    return (('D',d),)+fields(ix)
def omit(ix,j):return ix[:j]+ix[j+1:]

@cache
def E(x):
    # e^x <= upper < e^x+1e-22, for 0<=x<2.
    assert 0<=x<2
    z=sum(x**j/fac(j) for j in range(36))+2*x**36/fac(36)
    return F(ceil(z*10**24),10**24)
def decay(x):
    # Both the Taylor tail and rational inversion are below eps.
    return F((10**24/E(x))//1,10**24)
def phi(x):
    assert x>0
    return cut((E(x)-1)/x)
def first(x):
    assert 0<x<1
    return cut((1+(x-1)*(E(x)-eps))/x**2)
@cache
def table(x,y):
    m=[]
    for i in range(3):
        row=[]
        for j in range(3):
            z=sum(F(W[u-1][v-1],u*v)*decay((u-i)*x+(v-j)*y)
                  for u in range(i+1,4) for v in range(j+1,4))
            row.append(z)
        m.append(tuple(row))
    return tuple(m)

# Uniform Fourier bound on a three-step time kernel. The single-cell
# transform decreases on [0,pi] by the autocorrelation formula.
ngrid=128
@cache
def angular():
    out=[]
    for i in range(ngrid):
        w=F(i,ngrid)
        # 4 arcsin(sqrt(w))^2, rounded down via the positive expansion.
        a=2*sum((4*w)**j/(j*j*comb(2*j,j)) for j in range(1,25))
        out.append((w,F(a*10**18//1,10**18)))
    return out
@cache
def gate(x):
    e=E(x)
    return [cut(((e-1)**2+4*e*w)/(x*x+t)) for w,t in angular()]
@cache
def weights(x,c,even=False):
    # r in [1,infty], by the chordal upper envelope of log interpolation.
    L1=phi(x)*sum(map(abs,c))
    a,b,d=c
    p0=(a+b+d)**2
    p1=-4*(a*b+b*d+4*a*d)
    p2=16*a*d
    def f(t):return p0+t*(p1+t*p2)
    peak=F()
    for i,v in enumerate(gate(x)):
        m=max(f(F(i,ngrid)),f(F(i+1,ngrid)))+max(F(),-p2)/(4*ngrid**2)
        peak=max(peak,v*m)
    L2=min(L1,root(peak))
    if even:
        # Keep the cosine transform. Freeze exp(x*t) at the cell
        # midpoint and bound the nonconstant part in L^1.
        peak=F()
        def cosine(w):return a+b*(1-4*w)+d*(1-12*w+16*w*w)
        for w,t in angular():
            sinc=min(F(1),4*w/t) if t else F(1)
            val=max(abs(cosine(w)),abs(cosine(w+F(1,ngrid))))+4*abs(d)/ngrid**2
            peak=max(peak,sinc*(1-w)*val**2)
        mid=E(x/2)
        L2=min(L2,mid*root(peak)+(mid-1)**2*sum(map(abs,c))/x)
    mid=root(L1*L2)
    def factor(j):
        t=F(2*min(j,scale-j),scale)
        l,r,u=(L1,mid,2*t) if t<=F(1,2) else (mid,L2,2*t-1)
        return cut((1-u)*l+u*r)
    return tuple(factor(j) for j in range(scale+1))

@cache
def profile(tags,x,c,even=False):
    a=weights(x,c,even)
    return {j:cut(a[j]*v) for j,v in norms(tags).items()}
def dual(left,middle,right):
    m=plain(middle)
    return min(cut(x*y*m[scale-i-j]) for i,x in left.items() for j,y in right.items()
               if i+j<=scale and m[scale-i-j] is not None)

def decomposition(C):
    # Symmetric rank-one pivot on C11, and two residual axes.
    a,b,d=C
    assert a[0]>0 and b[1]>0 and b[2]==d[1]==d[2]==0
    r=root(F(9,10)*a[0]*b[1])
    u=(r,-b[1],F())
    left=(a[0]-r*r/b[1])/2
    m=(left,a[1]+r,a[2])
    n=(left,b[0]+r,d[0])
    unit=(F(1),F(),F())
    rows=((1/b[1],u,u),(F(1),unit,m),(F(1),n,unit))
    assert all(sum(l*v[i]*w[j] for l,v,w in rows)==C[i][j] for i,j in product(range(3),repeat=2))
    return rows

def cumulative(x,y,z,C):
    # Integral over l of |int_{t>=l} A(t)e^(xt) e^(-(x-z)(t-l)) dt|.
    # On each cell approximate A_m e^(xm) by b_m within 100 eps.
    assert z<0 and x-z>0
    b=[sum(r)*phi(y) for r in C]
    M=32
    mass=F()
    for i in range(3):
        for j in range(M):
            low=F(j,M)
            high=low+F(1,M)
            # Evaluate at l=i+low, then control the integral by the
            # monotone exponential on each fixed later cell. For the
            # current cell exp(x*(l-i))*(1-exp(z*(i+1-l)))/(-z).
            L=U=F()
            for k in range(i,3):
                if k==i:
                    a=E(x*low)*(1-decay((-z)*(1-high)))/(-z)
                    d=E(x*high)*(1-decay((-z)*(1-low)))/(-z)
                else:
                    v=(1-decay(-z))/(-z)
                    a=decay((x-z)*(k-i-low))*v
                    d=decay((x-z)*(k-i-high))*v
                assert a<=d
                L+=min(b[k]*a,b[k]*d)
                U+=max(b[k]*a,b[k]*d)
            mass+=max(abs(L),abs(U))/M
    # |z|>.05, each exponential error below eps, absolute b[k]<12.
    assert F('.05')<-z<1 and max(map(abs,b))<12
    return cut(mass+10**5*eps)

def run():
    total=Counter()
    rows=[]
    expected=[((0,),(2,1),(1,),3),((0,1),(2,),(1,),1),((0,),(2,),(1,1),1)]
    seq=[u for i,g,j,k in expected for u in ((i,g,j,k),(j,g,i,-k))]
    for (i,g,j,k),base in zip(seq,old['time']['rows'],strict=True):
        assert list(i)==base['i'] and list(j)==base['j'] and list(g)==base['g'] and k==base['k']
        H=g+j
        sigma=lambda t:sum(q[d] for d in t)
        x,y,z=h*sigma(i),h*sigma(j),h*(sigma(i)-sigma(H))
        C=table(x,y)
        pieces=decomposition(C)
        _,aa,bb,cc,_=map(F,base['kernel'])
        fee=Counter()
        carry=cumulative(x,y,z,C)
        for n,a in enumerate(i):
            U=fields(omit(i,n))
            for r,d in enumerate(H):
                remain=fields(omit(H,r))+U
                options=[remain,paired(omit(H,r))+U]
                # D and the other two legs of H are at the same time.
                # Grouping with a score, derivative or other branch is excluded.
                w=omit(H,r)
                prices=[(('D',d),)+L for L in options]
                for idx,field in enumerate(w):
                    prices.append(compound(d,(field,))+fields(omit(w,idx))+U)
                v=sum(min(plain(((tag,a),)+L)[scale] for L in prices) for tag in 'UT')
                b=min(plain((('D',a),('J',d))+L)[scale] for L in options)
                if not U:
                    prod_price=root(F(joint['2'+'adc'[a]+'adc'[d]+'0']['upper']))
                    v=min(v,(A['U',a][2]+A['T',a][2])*prod_price)
                fee['cumulative']+=y*carry*v
                fee['commutator']+=y*aa*b
                fee['prior_first']+=y*aa*v
            for r,d in enumerate(j):
                V=compound(d,omit(j,r))
                G=paired(g)
                for tag in 'UT':
                    left=((tag,a),)+U
                    plain_v=dual(norms(left),G,norms(V))
                    fee['VD_plain']+=bb*plain_v
                    z0=sum(l*dual(profile(left,x,w),G,profile(V,y,m)) for l,w,m in pieces)
                    z0+=10000*eps*plain_v
                    fee['VD']+=min(z0,bb*plain_v)
                # By antisymmetry take the difference on i and the average
                # on j. Only the late time remains a pure convolution.
                deriv=[(('R',a),('J',None))+U]
                if U:deriv.append((('D',a),('J',U[0][1])))
                for Z in deriv:
                    pure=dual(norms(Z),G,norms(V))
                    fee['DD_plain']+=h*cc*pure
                    b0=10000*eps*pure
                    for t,c in enumerate(C):
                        b0+=(t*phi(x)+first(x))*dual(norms(Z),G,profile(V,y,c,True))
                    fee['DD']+=h*min(b0,cc*pure)
        for label,u in fee.items():total[label]+=F(abs(k),3)*u
        rows.append(dict(tags=[i,g,j,k],area=text(carry),old_area=text(aa),
                         charge={label:text(u) for label,u in fee.items()}))
    # The two d,d coefficients in the static mixed term cancel exactly.
    stat=F()
    for a,d in ((0,1),(1,0)):
        v=A['U',a][2]+A['T',a][2]
        w=root(F(joint['2'+'ad'[a]+'ad'[d]+'0']['upper']))
        stat+=2*v*w
    total['static']=stat
    total['diagonal']=F(old['time']['delta'])
    loss=sum(total[tag] for tag in ('cumulative','commutator','VD','DD','static','diagonal'))
    loss0=sum(total[tag] for tag in ('prior_first','commutator','VD_plain','DD_plain','static','diagonal'))
    bound=loss+F(old['time']['curvature'])
    assert 0<loss<loss0<F(old['time']['abs_loss'])
    return dict(rows=rows,total={k:text(t) for k,t in total.items()},unfiltered=text(loss0),
                abs_loss=text(loss),abs_F=text(bound))
if __name__=='__main__':
    print(json.dumps(run(),indent=1))
