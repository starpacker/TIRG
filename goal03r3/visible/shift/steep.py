"""Analytic Gibbs prices using Wick contraction bounds on the centered log-weight."""
from moments import *
from exchange import coords,add,rr
@lru_cache(None)
def gaussian(delta='2.67010586735269',n=48):
    count,K,q,link,key,rows=row()
    A,W,D=rows[n]
    s=(0,0,0)
    g=R(delta)
    Q={i:g+K[i] for i in count}
    assert min(w.a for w in W.values())>=0
    l=(A+3*sum(cnt*W[key(i,i,s)]*(1/Q[i]-1/q[i]) for i,cnt in count.items()))/sq(g)
    B={i:3*W[key(i,i,s)]/(Q[i]*sq(g)) for i in count}
    tr=Counter()
    for (i,j,k),cnt in link.items():tr[k]+=cnt*36*W[key(i,j,k)]**2/(Q[i]*Q[j]*Q[k])
    v=sum(tr.values())
    r=max(up(t/count[i]) for i,t in tr.items())
    @lru_cache(None)
    def g0(p):
        if p==0:return R(1)
        return sum(comb(p-1,j-1)*factorial(j-1)*2**(j-1)*sum(m*B[i]**j for i,m in count.items())*g0(p-j) for j in range(2,p+1))
    v22=sum(up(t*t/count[i]) for i,t in tr.items())
    r1=v22/(v*v)
    b00=B[s]/3
    b2=sum(count[i]*B[i]**2 for i in B)
    bv=sum(B[i]*tr[i] for i in B)
    m4=3*l**4+24*l**3*b00+6*l*l*(v/6+4*b2)+12*l*bv+(3+90*r1)*(v/6)**2
    @lru_cache(None)
    def ug(p):
        if p==2:return sq(l*l+v/6)
        if p==4:return m4**R(".25")
        k=2*((p+3)//4)
        G=(v+(p-2)*r+(p-2)*mgf(p,v,r))/2
        z=(4*l*g0(k)**(R(1)/k)+G)/3
        a=sq((p-1)*(l*l+z))
        c=l*l*ug(p-2)**(p-2)
        for _ in range(20):a=((p-1)*(c+z*a**(p-2)))**(R(1)/p)
        return a
    assert l>0
    return l,{p:ug(p)**p for p in range(2,22,2)}

def curvature():
    q,c,s=coords()
    from math import lcm
    from fractions import Fraction as F
    d=lcm(*(v.denominator for v in c.values()))
    U={i:int(d*v) for i,v in c.items()}
    B=Counter()
    for i,x in U.items():
        for j,y in U.items():B[add(i,j)]+=x*y
    L=sum(c.values())
    rem=q-1-L/2
    M=3*(q-1)**2/2-(q-1)*L/2+L*L/8
    T=sum(b*b for b in B.values())
    v4=F(T,24*d**4)
    lam=[x*sum(y*B[add(i,j)] for j,y in U.items()) for i,x in U.items()]
    assert sum(lam)==T
    r1=F(sum(x*x for x in lam),T*T)
    r2=F(sum(b**4 for b in B.values()),T*T)
    kurt=3+96*r1+108*r2+432*min(r1,r2)
    K=rr(kurt)**R('.25')*sq(rr(v4))
    H=rr(abs(rem))*sq(rr(sum(a*a for a in c.values()))/2)
    cap=rr(M)
    C=(iv.exp(cap)-1-cap)/(cap*cap)
    print('D4 norm, remainder, cap, quadratic upper',*map(num,(K,H,cap,C)),flush=True)
    return H+C*(K+R(15)**R('.25')*H)**2
def prices():
    corr=curvature()
    l,m=gaussian()
    q=R('2.67010586735269')
    out={}
    for p in range(2,12,2):
        allzero=R(0) if p<4 else l**p*comb(p,4)*factorial(p-4)/(2**((p-4)//2)*factorial((p-4)//2)*q*q)
        out[p]=m[p]-allzero+corr*sq(m[2*p])
        print(p,'Gaussian upper, zero, shift upper',num(m[p]),num(allzero),out[p].b,flush=True)
    return out
if __name__=='__main__':prices()
