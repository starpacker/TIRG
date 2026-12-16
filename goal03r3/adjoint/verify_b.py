"""Interval certificate for a diagonal minus rank-one observable metric."""
from schur import iv,asiv,exact,R,here,np
def verify(B,b,k,m,omega,D,steps=256,verbose=False):
    assert np.shape(B)==np.shape(b)==(2,64)
    assert np.shape(omega)==(63,2)
    assert steps>0 and int(steps)==steps
    assert exact(D)>0
    old=iv.dps
    iv.dps=48
    try:
        x=asiv(D)/32
        C=(iv.exp(x)+iv.exp(-x))/2-1
        S=(iv.exp(x)-iv.exp(-x))/2
        assert C>0 and S>0
        W=[[asiv(v) for v in row] for row in omega]
        assert all(v>0 for row in W[1:] for v in row)
        for q in range(2):
            assert B[q,63]>=0 and b[q,63]==0
            K,M=asiv(k[q]),asiv(m[q])
            assert K>0 and M>0
            beta=[asiv(v) for v in B[q,62::-1]]
            bb=[asiv(v) for v in b[q,62::-1]]
            assert all(v>0 for v in beta)
            z=[u/v for u,v in zip(bb,beta)]
            slack=1-sum(u*v for u,v in zip(bb,z))
            assert slack>0
            a=[C*row[q]+S*row[1-q] for row in W[1:]]+[R(0)]
            d=[1/(x+1/(M*y)) for x,y in zip(a,beta)]
            y=[v*u for v,u in zip(d,z)]
            h=M*slack+sum(u*v for u,v in zip(z,y))
            # Q(lambda) >= interpolation of endpoints - steps^-2 times diagonal.
            inv=[R(0)]+[1/row[q] for row in W[1:]]
            diag=[u-v-1/K for u,v in zip(d,inv)]
            coeff=[u+v for u,v in zip([R(0)]+d[:-1],inv)]
            maxprice=R(0)
            minpivot=R(10**4)
            # A denser grid in the last 1/32 stabilizes the almost-unit roots.
            nodes=sorted(set([16*j for j in range(steps+1)]+list(range(steps//4))+[16*steps-j for j in range(steps//4)]))
            for j,v in enumerate(nodes):
                span=max(v-nodes[max(0,j-1)],nodes[min(j+1,len(nodes)-1)]-v)
                lam=2*R(v)/(16*steps)-1
                w=lam*lam-(R(span)/(16*steps))**2
                cost=R(0)
                for i in range(63):
                    e=diag[i]+w*coeff[i]
                    g=y[i]
                    if i:
                        p=lam*d[i-1]
                        u=p/pivot
                        e-=u*p
                        g+=u*tail-lam*y[i-1]
                    pivot,tail=e,g
                    assert pivot>0,(q,j,i,pivot)
                    minpivot=min(minpivot,pivot.a)
                    cost+=tail*tail/pivot
                assert cost<h,(q,j,cost,h)
                maxprice=max(maxprice,cost.b)
            if verbose:
                print('parity grid',q,steps,flush=True)
                print('metric slack, minimum pivot, relative cost <=',slack,minpivot,maxprice/h,flush=True)
        return True
    finally:iv.dps=old
def load():
    with np.load(here/'beta.npz') as ar:
        return tuple(ar[name] for name in ('beta','b','k','m','omega'))+(str(ar['D']),)
def upper(forward,backward,check=True):
    B,b,k,m,w,D=load()
    if check:verify(B,b,k,m,w,D)
    assert len(forward)==len(backward)==2
    assert all(exact(u)>=0 for u in (*forward,*backward))
    adj=sum(asiv(u)**2*asiv(v) for u,v in zip(forward,k))
    obs=sum(asiv(u)**2*asiv(v) for u,v in zip(backward,m))
    return iv.sqrt(64*adj*obs)
if __name__=='__main__':
    import sys
    n=int(sys.argv[1]) if len(sys.argv)>1 else 256
    B,b,k,m,w,D=load()
    verify(B,b,k,m,w,D,steps=n,verbose=True)
    print('D, k, m',D,tuple(map(float,k)),tuple(map(float,m)))
    print('example only',upper(('.00012','.00030'),('3e-6','1.5e-6'),check=False))
