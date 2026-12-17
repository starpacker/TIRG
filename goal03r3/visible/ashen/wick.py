"""Moment bounds by bridge momentum and flattening contiguous cubic networks."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"shift"))
import steep
from moments import *
from math import comb,factorial
@lru_cache(None)
def connected(i,j):
    # i linear and j cubic legs, labeled; rooted at a specified cubic if present.
    if i+j==0 or (i+j)%2:return 0
    if j==0:return int(i==2)
    if i>j+2:return 0
    ans=pair(i,j)
    for u in range(i+1):
        for v in range(1,j+1):
            if (u,v)!=(i,j):ans-=comb(i,u)*comb(j-1,v-1)*connected(u,v)*pair(i-u,j-v)
    assert ans>=0
    return ans
@lru_cache(None)
def pair(i,j):
    if (i+j)%2:return 0
    def moment(n):return factorial(n)//(factorial(n//2)*2**(n//2))
    return sum(comb(j,k)*(-3)**k*moment(i+3*j-2*k) for k in range(j+1))
def moment_bound(n=24,degree=10):
    count,K,q,link,key,rows=row()
    A,W,D=rows[n]
    s=(0,0,0)
    l=A/sq(q[s])
    tr=Counter()
    for (i,j,k),cnt in link.items():tr[k]+=cnt*W[key(i,j,k)]**2/(q[i]*q[j]*q[k])
    v=sum(tr.values()); B=sq(v);r=sq(max(up(t/count[i]) for i,t in tr.items()))
    def cumulant(k):
        if k==2:return l*l+6*v
        if k==4:
            return steep.gaussian(n=n)[1][4]-3*(l*l+6*v)**2
        z=R(0)
        for j in range(k+1):
            i=k-j
            if not connected(i,j):continue
            h=(j-i)//2+1
            d=min(j,h//2 if i else max(2,h//2))
            z+=connected(i,j)*comb(k,j)*l**i*B**d*r**(j-d)
        return z
    mu={0:R(1)}
    kappas={}
    for k in range(2,degree+1,2):
        kappas[k]=cumulant(k)
        mu[k]=sum(comb(k-1,j-1)*kappas[j]*mu[k-j]for j in range(2,k+1,2))
    return mu
if __name__=='__main__':
    for n in (16,20,24,28,32,40,48):
        m=moment_bound(n,12)
        print(n,*[num(v)for v in m.values()],flush=True)
