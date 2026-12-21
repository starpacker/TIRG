"""Hidden path scores and a lower bound on the history covariance deficit."""
from pilot import *
from math import lcm
from itertools import combinations_with_replacement
def read(path):
    return json.loads((work.parent/(path+'.json')).read_bytes())
err=F(read('density_hist_radius/357')['error'])
g={bytes.fromhex(h):F(round(x*10**12),10**12) for h,_,x in read('density_adjoint4/g')}
Q=[q[i] for i in fh.vectors]
D=lcm(*(x.numerator for x in Q))
C=[int(D/x) for x in Q]
assert all(v*t==D for v,t in zip(Q,C))
def enc(h):return bytes(fh.index[i]for i in h)
@cache
def atlas():
    atlas={b'':b''}
    scal={b'':F(1)}
    for w,n in fh.reps():
        h=enc(w)
        G=fh.images(h)
        assert min(G)==h and len(G)==n
        atlas.update(dict.fromkeys(G,h))
        scal[h]=F(mul(w),n)/prod(q[p]for p in w)
    assert set(g)-set(scal)==set()
    return atlas,scal
def force(cam,s):
    obs=view(cam)+[neg(i)for i in view(cam)]
    A={}
    for k in obs:
        R={enc(w):v for w,v in defect(k,s).items()if set(w)-set(obs)}
        R[enc((k,))]=F(17 if s==1 else 23,40)
        A[k]=R
    L=lcm(*(v.denominator for T in A.values()for v in T.values()))
    return L,{k:{h:int(L*v)for h,v in R.items()}for k,R in A.items()}
def derivative(R,i):
    return {h.replace(bytes([i]),b'',1):v*h.count(i)for h,v in R.items()if i in h}
def product(R,T,out):
    # d(R)<=3 and d(T)<=2. Each occurrence is labelled.
    atlas0,_=atlas()
    for t,v in T.items():
        for h,u in R.items():
            out[atlas0[bytes(sorted(t+h))]]+=u*v*D**2
        for i,x in enumerate(t):
            z=t[:i]+t[i+1:]
            for h,u in R.items():
                if 122-x not in h:continue
                r=h.replace(bytes([122-x]),b'',1)
                w=v*u*C[x]*h.count(122-x)
                out[atlas0[bytes(sorted(r+z))]]+=w*D
                if not i and z and 122-z[0]in r:
                    out[atlas0[r.replace(bytes([122-z[0]]),b'',1)]]+=w*C[z[0]]*r.count(122-z[0])
def solve(cam,s,k,l,L,A):
    i=diff(k,neg(l))
    if i in A or i not in K:return
    R=Counter()
    for a,b in ((k,l),(l,k)):product(A[a],derivative(A[b],fh.index[i]),R)
    den=L**2*D**2
    m=F(R.pop(b'',0),den)
    v=sum(atlas()[1][h]*r*r for h,r in R.items())/den**2
    ctr=m+sum(g[h]*r/prod(Q[j]for j in h)for h,r in R.items()if h in g)/den
    lower=max(F(),abs(ctr)-err*sq(v))
    return dict(i=i,k=k,l=l,mean=float(m),center=float(ctr),err=float(err*sq(v)),cost=float(lower**2/q[i]))
def main(cam,s):
    L,A=force(cam,s)
    print(len(atlas()[0]),flush=True)
    z=0
    O=view(cam)
    for a,k in enumerate(O):
        for l in O[a:]+[neg(t)for t in O[a:]]:
            r=solve(cam,s,k,l,L,A)
            if r:
                print(r,flush=True)
                z+=r['cost']*(2 if k in (l,neg(l))else 4)
    print('unadjusted',z)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]))
