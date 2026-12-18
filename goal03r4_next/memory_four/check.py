"""Pure integer/rational verification for the exact optimizer and stability.
No dependence on floating arithmetic or an LP solver.
"""
from pair import *
def display(z,n=45):
    assert z>=0
    q=int(z*10**n)
    return f'{q//10**n}.'+str(q%10**n).zfill(n)
def certificate():
    rows=[list(map(int,s.split())) for s in Path(__file__).with_name('design.txt').read_text(encoding='ascii').splitlines()]
    P,E=make()
    assert len(P)==143 and len(E)==782 and len(rows)==11+len(E)
    v,B,weight=rows[0],rows[1:11],rows[11:]
    assert all(len(t)==10 for t in rows[:11])
    assert len(W)==123 and sum(E.values())==599011
    n=[sum(shell(x)==k for x in W) for k in S]
    d=10**50;eps=10**8;h=10**9
    assert min(v)>eps and 40*(max(v)+eps)<d
    # Build the cubic equation and its derivative at v/d with common denominators.
    val=[-4*n[i]*v[i]*d*d for i in range(10)]
    jac=[[-4*n[i]*d*d*int(i==j) for j in range(10)] for i in range(10)]
    count=[0]*10
    for q,m in E.items():
        ids=list(map(sid.__getitem__,q))
        for a,i in enumerate(ids):
            count[i]+=m
            r=ids[:a]+ids[a+1:]
            val[i]+=m*prod(v[j] for j in r)
            for k,j in enumerate(r):
                jac[i][j]+=m*prod(v[l] for l in r[:k]+r[k+1:])
    total=max(F(v,4*m) for v,m in zip(count,n))
    assert total<=123**2
    U=max(F(sum(map(abs,b)),h) for b in B)
    residual=max(abs(sum(F(b[j]*val[j],4*h*n[j]*d**3) for j in range(10))) for b in B)
    defect=max(sum(abs(int(i==k)-sum(F(b[j]*jac[j][k],4*h*n[j]*d*d) for j in range(10))) for k in range(10)) for i,b in enumerate(B))
    radius=F(eps,d)
    shrink=defect+U*total*6*radius/40
    assert residual<radius/2 and shrink<F(1,2)
    print('equation maximum cubic coefficient sum, inverse norm upper, shrink, center residual')
    print(total,display(U+F(1,10**11),11),display(shrink+F(1,10**17),17),display(residual+F(1,10**54),54))
    low=sum(m*(s-eps)**2 for m,s in zip(n,v))
    high=sum(m*(s+eps)**2 for m,s in zip(n,v))
    lo,hi=F(d*d,high),F(d*d,low)
    assert hi-lo<F('1e-37')
    print('sharp B4 enclosed, displayed outwards')
    print(display(lo),display(hi+F(1,10**45)))
    # Normalize all weights orbit by orbit, then check margin for each
    # off-diagonal correction. The true root x is in [(v-eps)/d,(v+eps)/d].
    # Accumulate the output pair price in units d^-4, avoiding rounding.
    def value(t,sgn):
        return prod(v[sid[i]]+sgn*eps for i in t)
    left,right=Counter(),Counter()
    for (e,m),r in zip(E.items(),weight):
        opts=sorted(set(pairs(e)))
        assert len(opts)==len(r) and 1000*min(r)>120*sum(r)
        for (a,b),u in zip(opts,r):
            for t in [a,b]:
                left[t]+=F(m*u*value(e,-1),2*sum(r))
                right[t]+=F(m*u*value(e,1),2*sum(r))
    checks=[]
    for (i,j),m in P.items():
        if i==j:continue
        # If k is the orbit of (i,j), the quartet with doubled representatives
        # has exactly the two options k|k, and (i,i)|(j,j).
        t=(i,j)
        e=canon((i,i,j,j))
        assert E[e]==3*m and len(set(pairs(e)))==2
        assert (t,t) in pairs(e)
        cost0=F(m*value(t,-1)**2*d*d,high)
        cost1=F(m*value(t,1)**2*d*d,low)
        assert cost0<=cost1 and left[t]<=right[t]
        checks.append(max(abs(cost1-left[t]),abs(right[t]-cost0))/(E[e]*value(e,-1)))
    assert len(checks)==133 and max(checks)<F(1,10**5)
    print('off-diagonal constraints, maximal needed movement, guaranteed min allocation')
    print(len(checks),display(max(checks)+F(1,10**16),16),'0.11999')
    # every amplitude is positive, hence equality also fixes every phase
    assert all(neg(k) in W for k in W)
    for k in W:
        if dot(k)>1:
            e=next(i for i in range(3) if k[i])
            x=tuple((1 if k[i]>0 else -1) if i==e else 0 for i in range(3))
            y=tuple(a-b for a,b in zip(k,x))
            assert y in W and dot(y)<dot(k)
    print('all checks passed')
    return lo,hi
if __name__=='__main__':
    assert __debug__
    certificate()
