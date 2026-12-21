"""First finite-lag residual of two stationary observables, in raw field units."""
from fractions import Fraction as F
from math import prod,factorial as fac,isqrt,ceil
from collections import Counter
from itertools import product
from functools import lru_cache
from pathlib import Path
import json,sys
home=Path(__file__).resolve().parent
def load(x):return json.loads((home.parent/x).read_bytes())
M=load('density_history_filter/moments.json')
tail=load('density_prefix/tail.json')
stat=load('density_phase_current/dual.json')['means']
sigma=F(tail['sigma']); tau2=F(tail['tau2'])
h=F(1,250)
modes={'a':(1,0,0),'c':(1,2,0),'d':(-1,-1,0),'e':(2,1,0)}
K={k:9*sum(i*i for i in k)for k in product(range(-3,4),repeat=3)if sum(i*i for i in k)<=9}
q={k:F('2.974')+a for k,a in K.items()}
def neg(p):return tuple(-i for i in p)
def diff(k,p):return tuple(i-j for i,j in zip(k,p))
def sh(k):return {9:'a',18:'d',45:'c'}[K[k]]
def n(k):return {9:6,18:12,45:24}[K[k]]
def code(k):return k if next(i for i in k if i)>0 else neg(k)
def fmt(x,up=True):
    z=10**21
    i=ceil(x*z)if up else (x*z)//1
    return ('-'if i<0 else '')+str(abs(i)//z)+'.'+str(abs(i)%z).zfill(21)
def sq(x,up=True):
    z=10**32
    i=isqrt((x*z*z)//1)
    return F(i+int(up and i*i<x*z*z),z)
def expon(x):
    assert 0<x<1
    # alternating Taylor brackets through terms 21 and 22
    y=sum((-x)**i/fac(i)for i in range(22))
    return y,y+x**22/fac(22)
def kernels(a,b):
    a,b=sorted((a,b))
    A,B=expon(a*h),expon(b*h)
    k=[(A[i]-B[1-i])/(b-a)for i in [0,1]]
    j=[((1-A[1-i])/a-(1-B[i])/b)/(b-a)for i in [0,1]]
    assert 0<k[0]<=k[1] and 0<j[0]<=j[1]
    return k,j
@lru_cache(None)
def defect(k,s):
    # Exact ordered D or D-2U Wick kernel before combining equal words.
    out=Counter()
    out[k,]=F('1.974')-(F('.824')**2+sum(1/v for v in q.values()))/2
    for i in K:
        j=diff(k,i)
        if j in K:
            d=F(K[i]+K[j]-K[k],100)-F('.412')
            u=((K[i]-K[k])*q[i]+(K[j]-K[k])*q[j])/(50*(q[i]+q[j]+q[k]))
            out[tuple(sorted((i,j)))]+=d+(s-1)*u
        for l in K:
            m=diff(j,l)
            if m in K:out[tuple(sorted((i,l,m)))]-=F(1,6)
    return out
def legs(W):
    return [(k,W[:i]+W[i+1:])for i,k in enumerate(W)]
def marked(W,s):
    out=Counter()
    for k,R in legs(W):
        z=defect(k,s)
        for p in R:
            new=Counter()
            for H,x in z.items():
                new[tuple(sorted(H+(p,)))]+=x
                if neg(p)in H:
                    j=H.index(neg(p))
                    new[H[:j]+H[j+1:]]+=x*H.count(neg(p))/q[p]
            z=new
        out.update(z)
    return out
def cov(X,Y=None):
    if Y is None:Y=X
    return sum(v*Y[H]*prod(fac(i)for i in Counter(H).values())/prod(q[p]for p in H)
               for H,v in X.items()if H in Y)
def conjugate(X):
    return {tuple(sorted(neg(i)for i in H)):x for H,x in X.items()}
def mon(W,p):
    m=Counter(code(k)for k in W)
    def avg(p):return prod(F(fac(l*p//2))/q[k]**(l*p//2) for k,l in m.items())
    a=avg(p)
    u=a+sigma*sq(avg(2*p)-a*a)
    for _ in range(p.bit_length()-1):u=sq(u)
    return u
def D4(k,s):
    return sq(F(M[str(s)][sh(k)]['norm4_squared']))
def rms(W,s):
    if len(W)==1:
        col=M[str(s)][sh(W[0])]
        m=sq(F(col['ranks']['0']))
        v=sq(F(col['ranks']['0']),False)-F(1,10**6)
        d=cov(defect(W[0],s))
        assert v<=d<=m
        return sq(d+sigma*sq(F(col['v4'])-d*d))
    return sum(D4(k,s)*mon(R,4)for k,R in legs(W))
def Tbound(X,Y):
    # Either spectator product empty, otherwise two L8 factors.
    w=Counter()
    for W,Z in ((X,Y),(Y,X)):
        for k,R in legs(W):
            for j,S in legs(Z):
                v=D4(j,1)*mon(R,8 if S else 4)*mon(S,8 if R else 4)
                if len(Z)==1 and not R:v=min(v,rms(Z,1))
                w[sh(k)]+=v
    return 2*sq(tau2*sum(v*v/n(modes[i])for i,v in w.items()))
@lru_cache(None)
def simplex(a,b,y):
    # Integral K(a,b;h-s)*exp(-ys), Taylor envelopes over a 2-simplex.
    d=[F(1)]+[F() for _ in range(22)]
    for z in (a,b,y):
        for j in range(1,len(d)):d[j]+=z*d[j-1]
    lo=sum((-h)**(i+2)*v/fac(i+2)for i,v in enumerate(d[:-1]))
    return (lo,lo+h**24*d[-1]/fac(24))
def gaussian_response(a,b,F0,F1,G0,G1,j):
    z=Counter()
    for i,P,R in [(1,G1,F0),(-1,F1,G0)]:
        R=conjugate(R)
        for H,v in P.items():
            if H not in R:continue
            z[sum(q[p]for p in H)]+=i*v*R[H]*prod(fac(w)for w in Counter(H).values())/prod(q[p]for p in H)
    assert sum(z.values())==cov(G1,conjugate(F0))-cov(F1,conjugate(G0))
    assert simplex(a,b,0)[0]<=j[1] and simplex(a,b,0)[1]>=j[0]
    v=[sum(x*simplex(a,b,y)[i if x>=0 else 1-i] for y,x in z.items())for i in [0,1]]
    assert v[0]>0
    return [fmt(v[i]/j[1-i],bool(i)) for i in [0,1]]
def case(key):
    if key=='c':
        X=(modes['c'],);Y=tuple(modes[i]for i in 'add')
        norm=2
    else:
        i,j=(modes[p]for p in key)
        X=(j,neg(j));Y=(i,neg(i));norm=1
    a,b=[sum(q[i]for i in W)for W in (X,Y)]
    assert all(neg(i)not in Y for i in X)
    k,j=kernels(a,b)
    F0,F1,G0,G1=[marked(W,s)for W in (X,Y)for s in (1,-1)]
    gfloor=sq(cov(F0)*cov(G1),False)+sq(cov(F1)*cov(G0),False)
    gaussian=cov(G1,conjugate(F0))-cov(F1,conjugate(G0))
    raw=rms(Y,-1)*rms(X,1)+rms(X,-1)*rms(Y,1)
    rem=Tbound(X,Y)
    pilot=F(str(stat[key]))
    return dict(alpha=str(a),beta=str(b),norm=norm,K=[fmt(v,bool(i))for i,v in enumerate(k)],
        intK=[fmt(v,bool(i))for i,v in enumerate(j)],L1_over_K=fmt(j[1]/k[0]),
        gaussian_unconditioned_contraction=fmt(gaussian),
        gamma_OU_average=gaussian_response(a,b,F0,F1,G0,G1,j),
        gamma_triangle_floor=fmt(gfloor,False),mu_main=fmt(raw),mu_T=fmt(rem),
        all_lags_abs_J_micro_floor=fmt(gfloor*h*(sq(F(2),False)-1)*10**6/norm,False),
        all_lags_spectral_J_micro_floor=fmt(gfloor*h*10**6/(10*norm),False),
        required_J_micro=fmt((raw+rem)*j[1]/k[0]*10**6/norm),
        required_J_micro_gamma_scheme_floor=fmt(gfloor*j[0]/k[1]*10**6/norm,False),
        residual_budget_if_J_2micro=fmt(norm*F(2,10**6)*k[0]/j[1],False),
        illustrative_J_micro=str(pilot),residual_budget_if_pilot=fmt(norm*pilot*k[0]/(10**6*j[1]),False))
def run():return {k:case(k)for k in ('c','ad','ac','dc','ae')}
if __name__=='__main__':
    z=run()
    for k,v in z.items():
        print(k,*[v[p]for p in ('residual_budget_if_J_2micro','mu_main','mu_T','gamma_triangle_floor','required_J_micro_gamma_scheme_floor','gaussian_unconditioned_contraction')])
    f=home/'checked.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as g:json.dump(z,g,indent=2);g.write('\n')
    else:assert json.loads(f.read_bytes())==z
