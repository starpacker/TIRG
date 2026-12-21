"""Independent ordered-pair check for the visible velocity envelope."""
from visible import *
from itertools import combinations_with_replacement
from collections import defaultdict
def check(channel):
    O=[(1,0,0),(1,1,0),dict(A=(1,2,0),B=(2,1,0))[channel]]
    labels={a:k for k,v in enumerate(O)for a in [v,neg(v)]}
    rows=Counter();pairs=Counter();visible=Counter();Z=Counter();cols=Counter()
    for i,j in combinations_with_replacement(K,2):
        k=tuple(x+y for x,y in zip(i,j))
        if k not in labels:continue
        # Subtract the gradient of the Gaussian scalar Poisson solution.
        dot=lambda a,b:sum(x*y for x,y in zip(a,b))
        w=lambda a,b:-F('.412')-F('.18')*dot(a,b)
        avg=(Q[k]*w(i,j)+Q[i]*w(neg(k),j)+Q[j]*w(neg(k),i))/(Q[i]+Q[j]+Q[k])
        v=(w(i,j)-avg)**2/(Q[i]*Q[j])
        assert v==u2(k,i,j)
        if i not in labels and j not in labels:
            rows[k]+=(2 if i==j else 4)*v
            cols[i]+=v
            if i!=j:cols[j]+=v
        elif i in labels and j in labels:
            assert i!=j
            visible[tuple(sorted((labels[i],labels[j])))]+=4*v
        else:
            h,o=(i,j)if j in labels else(j,i)
            pairs[h,k,labels[o]]=4*v
            Z[h]+=1
    p=Counter();tr=Counter()
    for (h,k,j),v in pairs.items():
        p[k,j]+=v*Z[h];tr[j]+=v
    e,s,c,m,var,data=block(channel)
    assert (e,s,c)==(max(rows.values()),max(cols.values()),min(max(p.values()),max(tr.values())))
    second=F()
    for a,x in visible.items():
        for b,y in visible.items():
            w=x*y
            for n in Counter(a+b).values():w*=fac(n)
            second+=w
    assert (m,var)==(sum(visible.values()),second-m*m)
    # R~Gamma(3,1). Expand (R-b)^l, then use the exact integer Gamma survival sum.
    b=F(load('density_visible_flow/prices')[channel]['cut'])
    for l,w in [(1,3+2*b+b*b/2),(2,12+6*b+b*b)]:
        a=sum(((-b)**(l-j)*fac(l))*fac(j+2)/F(2*fac(j)*fac(l-j))*sum(b**i/fac(i)for i in range(j+3)) for j in range(l+1))
        assert a==w
    print(channel,'HH',len(rows),'HO',len(pairs),'OO',len(visible))
if __name__=='__main__':
    for t in 'AB':check(t)
    assert run()==load('density_visible_flow/prices')
