"""Exact circular moments of U_k from walks in a single translation class."""
from response import *
from math import isqrt,lcm
def root(x,n=2,prec=10**23):
    assert x>=0
    w=(x.numerator*prec**n+x.denominator-1)//x.denominator
    if not w:return F()
    if n==2:return F(1+isqrt(w-1),prec)
    v=(1<<(1+(w.bit_length()-1)//n))
    while True:
        y=((n-1)*v+w//v**(n-1))//n
        if y>=v:break
        v=y
    if v**n<w:v+=1
    assert (v-1)**n<w<=v**n
    return F(v,prec)
def cumulant(slot,pmax=48):
    assert pmax%2==0
    i=slots[slot]
    # 2M is the real part matrix of 2 U_i in standardized coordinates.
    def u(a,b):
        assert c.w[a]+c.w[b]in(c.w[i],-c.w[i])
        qa,qb,qk=(F(c.q[v],500)for v in (a,b,i))
        return ((qa-qk)*qa+(qb-qk)*qb)/(50*(qa+qb+qk))
    edges={(a,b):u(122-a,b)*F(500,c.q[a])for a in range(123) for b in range(123)
           if c.w[b]-c.w[a]in (c.w[i],-c.w[i])}
    den=lcm(*(v.denominator for v in edges.values()))
    walk=defaultdict(list)
    for (a,b),v in edges.items():walk[a].append((b,int(v*den)))
    A={(i,i):1 for i in range(123)}
    m=[F(1)]
    tr=Counter()
    for l in range(1,pmax+1):
        B=Counter()
        for (a,b),v in A.items():
            for d,c0 in walk[b]:B[a,d]+=v*c0
        A=B
        trace=sum(v for (a,b),v in A.items()if a==b)
        if l%2:assert trace==0
        tr[l]=F(trace,2*den**l)
        m.append(sum(F(fac(l-1),fac(l-j))*tr[j]*m[l-j]for j in range(1,l+1)))
    assert tr[2]==sum(u(a,b)**2*F(500**2,c.q[a]*c.q[b])for a in range(123)
                     for b in range(123)if c.w[a]+c.w[b]==c.w[i])
    return {j:root(m[j]*4**(j//2)/comb(j,j//2),j)for j in range(2,pmax+1,2)}
if __name__=='__main__':
    for i in range(3):print(i,{j:float(v)for j,v in cumulant(i).items()})
