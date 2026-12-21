"""Exact Gram sums for the radial force differences and high single-mode controls."""
from launch import *
from itertools import product,combinations_with_replacement
from math import gcd
from formula import Q,A,S,shell,operate
import q4
assert S==[k for k in c.waves if any(k)] and Q==[1+c.K[c.rep(k)]for k in S]
def rep(k):return tuple(sorted(map(abs,k)))
def add(i,j):return tuple(a+b for a,b in zip(i,j))
def dot(i,j):return sum(a*b for a,b in zip(i,j))
K=(1,*shell)
D=lcm(*(5*k+3 for k in K))
den=5000000*D*D
p={i:5*D//(8+45*dot(i,i))for i in S}
u={i:p[i]*9*dot(i,i)for i in S}
cs=F('2.74')
@cache
def gram():
    pairs={(i,j):add(i,j)for i in S for j in S}
    rank={k:K.index(1+9*dot(k,k))if dot(k,k)<=9 else -1 for k in set(pairs.values())}
    t={i:Counter()for i in S}
    groups={rep(h):Counter()for h in set(pairs.values())}
    N=Counter(map(rep,set(pairs.values())))
    M=Counter(map(rep,S))
    slots={g:Counter()for g in M}
    for (i,j),h in pairs.items():
        if rank[h]>=0:t[i][rank[h]]+=p[i]*p[j]*81*dot(i,j)**2
    for i,j,k in combinations_with_replacement(S,3):
        l=tuple(-a-b for a,b in zip(pairs[i,j],k))
        if l<k or l not in p:continue
        word=(i,j,k,l)
        mult=24//prod(fac(m)for m in Counter(word).values())*prod(p[x]for x in word)
        terms=Counter()
        for a,b,d in ((j,k,l),(k,l,j),(l,j,k)):
            h=pairs[i,a]
            if rank[h]>=0:terms[rank[h]]+=81*dot(i,a)*dot(b,d)
        # Each of the four first-leg and six ordered-subset classes, before division.
        incidence=[slots[rep(h)]for h in word]+[groups[rep(pairs[i,a])]for a in (j,k,l)]
        for x,b in terms.items():
            for y,r in terms.items():
                z=b*r*mult
                for row in incidence:row[x,y]+=z
    return t,slots,M,groups,N
@cache
def form(weights):
    t,slots,M,groups,N=gram()
    d=lcm(*(v.denominator for v in weights))
    w=[int(v*d)for v in weights]
    T=den*d
    def contracted(table):
        return {j:sum(w[x]*w[y]*a for (x,y),a in z.items())for j,z in table.items()}
    a=contracted(slots);b=contracted(groups)
    assert 3*sum(a.values())==4*sum(b.values()) and min(a.values())>=0 and min(b.values())>=0
    e=F(sum(a.values()),36*T*T)
    s=sum(F(y*y,M[k])for k,y in a.items())/(36*T*T)**2
    j=sum(F(y*y,N[k])for k,y in b.items())/(27*T*T)**2
    H=sum(u.values())
    t0={i:sum(w[r]*z for r,z in row.items())for i,row in t.items()}
    f=[4*k+2*H*w[0]*u[i]for i,k in t0.items()]
    mean=F(2*sum(t0.values())+w[0]*H*H,T)
    v2=F(2*sum(x*x for x in f),T*T)
    return mean,v2+24*e,3*v2**2+F(48*sum(x**4 for x in f),T**4),1728*e**2+221184*s+145152*j
@cache
def mode(k):
    # Enumerate closed one-dimensional walks along k at each base Fourier site.
    tr=Counter()
    for i in S:
        T={i:1}
        for n in range(1,17):
            U=Counter()
            for j,v in T.items():
                for h in (k,tuple(-x for x in k)):
                    l=add(h,j)
                    if l in p:U[l]+=v*9*dot(j,l)*p[j]
            T=U;tr[n]+=T[i]
    assert all(tr[j]==0 for j in range(1,17,2))
    x=[F(1)]
    for j in range(1,9):
        x.append(sum(comb(2*j-1,2*l-1)*fac(2*l-1)*2**(2*l-1)*F(tr[2*l],(100*D)**(2*l))*x[j-l]for l in range(1,j+1)))
    y=[a*4**j/comb(2*j,j)for j,a in enumerate(x)]
    assert q4.moment(k)==y[1:5]
    return y
@cache
def upper(w,refine=False):
    m,v,_,_=form((F(),*w))
    assert (m,v)==operate([w[shell.index(a)]for a in Q])
    rows={2:m+rt(cs*v)}
    z=Counter()
    for k,i in zip(S,Q):z[rep(k)]+=w[shell.index(i)]
    for j in range(3,9):
        rows[j]=rt(cs,j)*sum(y*rt(mode(k)[j],j)for k,y in z.items())/2000
    a=m/form((F(1),)*9)[0]
    factors=(F(),F(3,4),F(1)) if not refine else tuple(F(k,8)for k in range(2,15))
    ans=[]
    for j in factors:
        b=j*a
        if b>=max(w):continue
        mu,var,x,y=form(tuple(i-b for i in (F(),*w)))
        mu=max(mu,F())
        u=rt(x,4)+rt(y,4)
        vals=rows.copy()
        vals[2]=min(vals[2],rt(cs*(mu**2+var)))
        vals[4]=min(vals[4],rt(cs*(mu**4+6*mu**2*var+4*mu*rt(var)*u**2+u**4),4))
        ans.append((b,vals))
    return ans
if __name__=='__main__':
    for w in [(F(1),)*8,tuple(A[Q.index(k)]**2 for k in shell)]:
        print(tuple(map(float,form((F(),*w)))))
        print([(float(a),float(v[2]),float(v[4]))for a,v in upper(w)])
