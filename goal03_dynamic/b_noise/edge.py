"""B under the same stationary generator. Re-price a single clean edge.
Use a fresh interpreter. No arrays or sampling.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial
from pathlib import Path
import json,sys
import causal

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'paired_caps'))
import narrow as n
from narrow import b,I,K,P,h,rt,out,old
assert n.here == here.parent/'paired_caps' and __debug__
n.second.update()
H,c2=n.projected()
b.e.H[2]=H
b.e.c.cache_clear()
assert out(H)==causal.prior['shell_H2']
c,mode,raw=b.e.c,b.mode,b.raw
q=[k+F('2.974') for k in K]
rho=[n.decay(v*h) for v in q]
avg=[n.decay(v*h,True) for v in q]
sq=[n.decay(2*v*h,True) for v in q]
D2=[F(n.read('free_mean/single')[str(k)][0]) for k in K]
D4=[rt(F(b.read('force_review/high2')[str(k)]['4'][0]),4) for k in K]
lam=b.lam
signed=[tuple(w[i]-sum(w)/2 for i in I) for w in product(*old.w)]
assert all(lam[i]==max(abs(z[i]) for z in signed) for i in I)
def other(i):return [t for t in I if t!=i]

# Stationarity of the product of two complex powers.
def pair2(i):
    j,l=other(i)
    up=P[j]+P[l]+D2[j]*rt(raw(j,l,2,4))+D2[l]*rt(raw(j,l,4,2))
    u=rt(up/(q[j]+q[l]))
    assert u<b.pair(i,4)
    return u
pairs=list(map(pair2,I))

def reprice():
    # Only in this process. Verify both original and modified prices.
    L,D,T,_=b.ou()
    assert [out(x) for x in (L,D,T)]==causal.prior['ou_clean'][:3]
    orig=b.pair
    try:
        b.pair=lambda i,p: pairs[i] if p==4 else orig(i,p)
        L=b.ou()[0]
        sensor,rows=n.sensor(list(map(F,causal.prior['noise_upper'])),c2)
    finally:
        b.pair=orig
    assert L<causal.L and sum(sensor)<causal.sensors
    return L,sensor

# Future conditional expectation of |T_i|^2, performed before applying Holder.
def force_piece(i,r=4,N=64):
    j,l=other(i)
    W=sum(comb(r,k)*lam[j]**(2*k)*lam[l]**(2*(r-k))*raw(j,l,2*(r-k),2*k)
          for k in range(r+1))
    df=rt(D2[i]**(r-2)*D4[i]**2,r)
    def cell(k):
        # Right endpoint for exponential, endpoint mean for the integral
        # of convex C_r before applying concavity of the root.
        def moment(v):
            return sum(comb(r,t)*(1-v)**(r-t)*v**t*factorial(t) for t in range(r+1))
        m=(moment(F(k,N))+moment(F(k+1,N)))/2
        z=q[i]*h*(1-F(k+1,N))
        return (n.decay(z)[1] if z else F(1))*rt(m,2*r)
    return h*rt(2*h)*df*rt(W,2*r)*sum(cell(k) for k in range(N))/N

def variance(i,j):
    # sup over all t, retaining the signed covariance of Mhat_j^- with M_j^-.
    return 2*h*max(z[i]**2*sq[j][1]+2*z[i]*z[j]*e*d+z[j]**2*e**2
                     for z in signed for e in (rho[i][0],F(1)) for d in avg[j])

def reverse_core(i,r):
    j,l=other(i)
    a=lam[i]*(rho[j][1]+rho[l][1])
    u,v=variance(i,j),variance(i,l)
    val=sum(comb(r,t)**2*factorial(t)*a**(2*(r-t))*comb(t,k)*u**k*v**(t-k)
            *raw(j,l,2*(r-k),2*(r-t+k)) for t in range(r+1) for k in range(t+1))
    return rt(val,2*r)

def reverse():
    # Combined a * endpoint and ahat * reverse innovation.
    c3=[rt(c(i,2)*c(i,4)**2,3) for i in I]
    vals=[h*rt(sum((cp[i]*reverse_core(i,r))**2 for i in I))
          for r,cp in [(2,[c(i,4) for i in I]),(3,c3)]]
    # One v, one D, and one final observed field.
    dv=h*h*rt(sum((c(i,6)*lam[i]*sum(avg[j][1]*D4[j]*mode(3-i-j,12)
                               for j in other(i)))**2 for i in I))
    # Symmetrize both time variables and both v labels. HS dominates op.
    c48=[rt(c(i,4)*c(i,6)) for i in I]
    def g(i,j):
        return max(abs(z[i]*x+z[j]*y) for z in signed
                 for x in (rho[j][0],F(1)) for y in (rho[i][0],F(1)))
    vv=h*h*rt(sum((c48[i]*c48[j]*g(i,j)*mode(3-i-j,12))**2
                  for i in I for j in other(i)))
    return vals,dv,vv

def run():
    L,sensor=reprice()
    pieces=[force_piece(i) for i in I]
    vals,dv,vv=reverse()
    R=sum(pieces)+min(vals)+dv+vv
    assert sum(pieces)<causal.D and R<causal.T+causal.V+causal.D
    return dict(pair_rms=list(map(out,pairs)),force=list(map(out,pieces)),
                conditional_rms=list(map(out,vals)),vD=out(dv),vv=out(vv),
                L=out(L),R=out(R),sensor=list(map(out,sensor)))
if __name__=='__main__':print(json.dumps(run(),indent=1))
