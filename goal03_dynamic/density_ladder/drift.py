from fisher import *
from itertools import combinations
def force():
    # D and D-U, unwhitened coefficients.
    D=defaultdict(Counter)
    C=defaultdict(Counter)
    K=[(v-1487)//500 for v in c.q]
    for d in range(4):
        for y in combinations_with_replacement(range(123),d):
            i=c.ix.get(sum(c.w[k] for k in y))
            if i is None:continue
            p={bytes(sorted(bytes(y).translate(G))) for G in c.trans}
            if bytes(y)!=min(p):continue
            if d==2:
                h0=(F(sum(K[j]for j in y)-K[i],100)-F('.412'))
                h=h0-sum(c.q[j]*(K[j]-K[i]) for j in y)*F(1,50*(c.q[i]+sum(c.q[j]for j in y)))
            else:h=h0=[c.S.bias,c.S.lin,0,-F(1,6)][d]
            z=F(len(p)*fac(d)*500**d,c.mul(y)*prod(c.q[k] for k in y))
            for l in range(d+1):
                a=h0*h0*z/comb(d,l);b=h*h*z/comb(d,l)
                for J in combinations(y,l):
                    key=rep(sum(c.w[k]for k in J))
                    C[d,l][key]+=b
                    D[d,l][key]+=a
    return D,C
def bound(rows,D):
    q=Counter()
    N=max(i for i,t in rows)
    assert N>=5
    for i in range(N+1):
        for j in range(4):
            for t in range(min(i,j)+1):
                n=i+j-2*t
                a=rows[i,i-t];b=D[j,j-t]
                z=sum(v*a[k]/mult(k)for k,v in b.items())
                q[n]+=comb(i,t)*comb(j,t)*fac(t)*root(z*fac(n))
    sig=F(read('density_high/summary')['bands']['144']['sigma'])
    return q[0]+sig*root(sum(y*y for n,y in q.items()if n))
def trial(rows):
    D,C=force()
    x=bound(rows,D);y=bound(rows,C)
    F0=F(read('density_multiplier_t/inputs')['tau'])
    up=read('density_ladder/fisher')
    sig=F(read('density_high/summary')['bands']['144']['sigma'])
    z=F0*root(F(up['energy'])+sig*root(F(up['variance'])))
    l,h=map(F,read('density_ladder/price')['center'])
    xup=F(above(x))
    yup=F(above(y+z))
    return dict(direct=above(x),shifted=above(y),residual=above(z),combined=above(y+z),
                direct_interval=[floor(l-xup),above(h+xup)],physical=[floor(l-yup),above(h+yup)])
if __name__=='__main__':
    a=defaultdict(Counter)
    for i,j,k,v in read('density_ladder/bins'):a[i,j][tuple(k)]=F(v)
    record('drift',trial(a))
