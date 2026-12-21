"""Gaussian matrix moment by blockwise row caps on both sides of the Hermitian dilation."""
from quadratic import *
def trim(x):return round_up(x,10**16)
def dir_moment(p,r,z):
    # ||D^(1/2)W||_r where D_i = z + K_i^(2/p), r <= p.
    assert r<=p and r%2==0
    def pay(j):
        if not j:return S0[r]**r
        # E rho^(r-2j) w^(2j) (T/w²)^(2j/p)
        n=min(mixed[r][j],grad[r][j-1]/9)
        return up(grad[r][j-1]**(2*j)*n**(p-2*j),p)
    return up(sum(comb(r//2,j)*z**(r//2-j)*pay(j) for j in range(r//2+1)),r)

@cache
def blocks(p,z):
    # d is a rational lower approximation used only for the matrix upper bound.
    d={i:z+(lower(K(i),p//2) if i!=o else 0) for i in S}
    def var(i,j):
        k=add(i,j)
        if k not in grid:return F()
        return trim(4*U(i,j)**2/(d[i]*q(j)))
    def stats(x):
        c=Counter(x)
        return sum(x),max(x),tuple(c.items())
    n=Counter(orbit(i) for i in S)
    return tuple(tuple((n[k],stats(v)) for k,v in block) for block in [
        [(k,[var(i,j) for i,j in pairs[k]]) for k in n],
        [(i,[var(i,j) for j in S]) for i in n]])

def length(cap,n):
    # Real Fourier vector, directional squared length as a sum of weighted
    # real Gaussian squares. Convexity allows omission of pair averaging.
    tr,maxv,weights=cap
    y=[F(1)]
    for k in range(1,n+1):
        cur=F()
        for v in range(1,k+1):
            s=sum(w**v*m for w,m in weights)
            cur+=comb(k-1,v-1)*fac(v-1)*2**(v-1)*s*y[k-v]
        y.append(trim(cur))
    return y

def price_block(block,h):
    k=h//2
    doub=sum(n*stats[0]**2 for side in block for n,stats in side)
    ans={2:trim(3*doub/2)}
    L=[[length(stats,k-1) for n,stats in side] for side in block]
    report=[]
    for m in range(3,k+1):
        prev=ans[m-1]
        v=up(prev,m-1)**(m-2)
        def side(b):
            rows=block[b]
            costs=[up(z[m-1],m-1) for z in L[b]]
            def one(c):
                g=sum(n*max(0,a[0]-c)*u for (n,a),u in zip(rows,costs))
                return c*prev+g*v,c
            return min(one(c) for c in [F()]+[a[0] for n,a in rows])
        u,c=side(0)
        w,d=side(1)
        ans[m]=trim((2*m-1)*(u+w)/2)
        report.append(dict(caps=[show(c),show(d)],trace=show(ans[m])))
    return {2*m:up(v,2*m) for m,v in ans.items()},report

def one(p):
    z=F('.02')
    r,h={4:(6,18),6:(8,24),8:(10,40),10:(12,60),12:(16,48)}[p]
    block=blocks(r,z)
    for side in block:assert sum(n for n,_ in side)==123
    assert sum(n*s[0] for n,s in block[0])==sum(n*s[0] for n,s in block[1])
    vals,details=price_block(block,h)
    x=vals[h]
    v=dir_moment(r,r,z)
    if p==4:
        assert F(1,h)+(F(1,3)/4+F(2,3)/6)==F(1,p)
        v=up(v**2*dir_moment(r,4,z),3)
    else:assert F(1,h)+F(1,r)<=F(1,p)
    return dict(upper=show(x*v),matrix=show(x),disp=show(v),r=r,h=h,
                trace4=show(vals[4]**4),steps=details)
def run():return {p:one(p) for p in orders}
if __name__=='__main__':print(json.dumps(run(),indent=1))
