"""Exact binning of Wick coefficient enclosures. No samples or archives."""
from kernels import *
from math import isqrt
assert __debug__
U=10**18
def up(x):
    if not x:return F()
    return F(isqrt(ceil(x*U*U)-1)+1,U)
def out(x,down=False):
    v=x*U//1 if down else ceil(x*U)
    return f'{v//U}.{v%U:018d}'

def prices(i,n,word,t):
    assert list(word.shape)==[n,len(np.atleast_1d(t.l))]
    # Q contains exact 500*q. Work in Python integers for products.
    lo,hi=[],[]
    for w,a,b in zip(word.T,np.atleast_1d(t.l),np.atleast_1d(t.h),strict=True):
        den=S*S*int(Q[i])*prod(int(Q[j]) for j in w)
        num=U*500**(n+1)*representatives[i]*prod(factorial(k) for k in Counter(w).values())
        a,b=int(a),int(b)
        lo.append(num*max(0,a,-b)**2//den)
        hi.append((num*max(-a,b)**2+den-1)//den)
    assert sum(hi)*comb(n,n//2)<2**60
    return sum(lo),np.array(hi,dtype=np.int64)

def tables(verify=None):
    H={}
    totals=[]
    for n in range(5):
        bins=np.zeros((n+1,13**3),dtype=np.int64)
        low=high=slots=0
        for i in representatives:
            if n==0 and i!=61:continue
            w,t=terms(i,n)
            if verify is not None:verify(i,n,w,t)
            a,b=prices(i,n,w,t)
            low+=a
            high+=int(b.sum())
            slots+=len(b)*representatives[i]
            assert high*comb(n,n//2)<2**60
            for l in range(n+1):
                for sel in combinations(range(n),l):
                    vec=XYZ[w[list(sel)]].sum(axis=0)
                    key=np.sort(abs(vec),axis=1)@np.array([169,13,1])
                    np.add.at(bins[l],key,b)
        for l in range(n+1):
            assert int(bins[l].sum())==high*comb(n,l)
            H[n,l]={int(k):F(int(bins[l,k]),U*comb(n,l)) for k in np.flatnonzero(bins[l])}
        totals.append(dict(order=n,energy=[out(F(low,U),True),out(F(high,U))],
                           norm_upper=out(up(F(high,U))),slots=slots))
        print('verified',totals[-1],file=sys.stderr,flush=True)
    return totals,H

@cache
def card(j):
    v=(j//169,j//13%13,j%13)
    assert tuple(sorted(v))==v
    return len(orbit(v))
def contract(totals,H,mode=True):
    energy=[F(z['energy'][1]) for z in totals]+[F('.006323302661')**2,F('.000537059878')**2]
    norms=[F() for _ in range(13)]
    costs=Counter()
    for n,m in product(range(7),repeat=2):
        for k in range(min(n,m)+1):
            a,b=n-k,m-k
            if not mode or min(n,m)>4:
                z=energy[n]*energy[m]
            elif n<=4 and m<=4:
                z=sum(u*H[m,b].get(j,0)/card(j) for j,u in H[n,a].items())
            elif n<=4:
                z=max(u/card(j) for j,u in H[n,a].items())*energy[m]
            else:
                z=max(u/card(j) for j,u in H[m,b].items())*energy[n]
            x=up(z*comb(n,k)*comb(m,k)*comb(a+b,a))
            norms[a+b]+=x
            costs[n,m]+=x
    assert norms[0]>=sum(energy)
    return dict(square_norms=[out(z) for z in norms],fourth_upper=out(sum(x*x for x in norms)))
def run(verify=None):
    totals,H=tables(verify)
    result=dict(low=totals,second=[out(sum(F(x['energy'][0]) for x in totals),True),
                  out(sum(F(x['energy'][1]) for x in totals)+F('.006323302661')**2+F('.000537059878')**2)],
                vector_only=contract(totals,H,False),with_momentum=contract(totals,H))
    return result
if __name__=='__main__':print(json.dumps(run(),indent=1))
