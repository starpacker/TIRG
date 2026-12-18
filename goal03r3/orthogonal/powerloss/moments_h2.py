"""Deterministic contractions for the odd trial at 48 on the same Wick reference."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'visible/shift'))
from steep import row,R,iv,sq,gaussian,curvature
from collections import Counter
from math import factorial,comb
iv.dps=43
def values():
    count,K,q,link,key,rows=row()
    A,W,D=rows[48]
    s=(0,0,0)
    g=R('2.67010586735269')
    Q={i:g+K[i] for i in count}
    assert all(Q[i].a<=q[i].b and q[i].a<=Q[i].b for i in Q)
    l,old=gaussian()
    assert min(w.a for w in W.values())>=0 and l>0
    B={i:3*W[key(i,i,s)]/(Q[i]*sq(g)) for i in count}
    tr=Counter()
    for (i,j,k),cnt in link.items():tr[k]+=cnt*36*W[key(i,j,k)]**2/(Q[i]*Q[j]*Q[k])
    v=sum(tr.values())
    v22=sum(t*t/count[i] for i,t in tr.items())
    b2=sum(count[i]*B[i]**2 for i in B)
    bv=sum(B[i]*tr[i] for i in B)
    sig=sq(32*l*l*b2+16*l*bv+R('3.5')*v22)/3
    c={i:4*l*B[i]+tr[i]/count[i] for i in count}
    sig2=sq(2*sum(count[i]*w**2 for i,w in c.items()))/3
    sig4=sq(v22/6)
    k2=(3*sig2**4+48*sum(count[i]*w**4 for i,w in c.items())/81)**R('.25')
    op=max(vv.b/count[i] for i,vv in tr.items())
    ratio=op**2/v22
    k4=(3+636*ratio)**R('.25')*sig4
    print('L2 split, L4 split',*[float(x.b) for x in (sig2,sig4,k2,k4)])
    z=l*l+v/6
    assert R('.03137')<z<R('.03138')
    m={p:x.b for p,x in old.items()}
    print('variance proxy, operator SD, linear coefficient',z,sig,l)
    for i in range(24):
        for p in range(6,13,2):
            # log-convex interpolation to estimate E|u|^{4(p-2)/3}
            k=R(4)*(p-2)/3
            lo=2*((2*(p-2))//3)
            d=(k-lo)/2
            v4=(m[lo]**(1-d)*m[lo+2]**d)**R('.75')
            # Centering: E u^{p-2} (G-z) <= ||G-z||4 ||u^{p-2}||_{4/3}.
            m[p]=min(m[p],((p-1)*(z*m[p-2]+(k2+k4)*v4)).b)
    # Constrain E_pi u^2 from below by the mean derivative at the origin plane.
    grad=A+3*sum(cnt*W[key(i,i,s)]*(1/(K[i]+1+R('3.36944')/2)-1/q[i]) for i,cnt in count.items())
    assert grad>0 and grad**2/(1+R('3.36944')/2)>R('.026732')
    print('derivative and u² lower',grad,grad**2/(1+R('3.36944')/2))
    corr=curvature()
    out=[]
    for p in range(2,10,2):
        allzero=R(0) if p<4 else l**p*comb(p,4)*factorial(p-4)/(2**((p-4)//2)*factorial((p-4)//2)*g*g)
        # Remove the constant part from the positive remainder by
        # normalizing E_gamma e^D. The unknown denominator is at least one.
        x=m[p]
        assert m[2*p]>x*x and 1>corr*x/sq(m[2*p]-x*x)
        excess=corr*sq(m[2*p]-x*x)-allzero
        assert excess>0
        price=x+excess
        if p==2:
            adj=(v/6+4*l*B[s]+4*b2)
            left=m[4]-3*l**4-2*l*l*adj
            assert left>0
            ctl=l*l*g*R('.395551')+v/6+corr*sq(left)
            print('zero control',ctl)
            price=min(price.b,ctl.b)
        print('p, old, new, Gibbs price',p,*[float(r.b) for r in (old[p],m[p],price)])
        out.append(price.b)
    assert all(x<R(y) for x,y in zip(out,('.037867','.006400','.004260')))
    return out
if __name__=='__main__':values()
