"""One-coordinate analytic signed MH gate and clipped-kink integral.
Deterministic test fields only, no trajectory or conditional population sample.
Floating sanity check, not interval arithmetic.
"""
import numpy as np
from math import comb,sqrt,pi,exp
from scipy.special import ndtr
from scipy.integrate import quad
from mh_local_affine_check import model,field,restrict,idx,K,h,state,logq
from mh_bridge_shape_descriptor import ebasis

def polynomial(x,a,b):
    # y=a+t b; exact Galerkin polynomial in t, no interpolation.
    X,A,B=field(x),field(a),field(b)
    G=[(K+1)*a+restrict(A**3)/6,(K+1)*b+restrict(A*A*B)/2,restrict(A*B*B)/2,restrict(B**3)/6]
    out=np.zeros(7)
    out[0]=h/4*np.sum(abs(model(x)[1])**2)
    for i in range(4):
     for j in range(4):out[i+j]-=h/4*np.vdot(G[i],G[j]).real
    for i in range(4):
       C=comb(3,i)*(A-X)**(3-i)*B**i
       out[i]+=np.mean((A+X)*C)/24
       out[i+1]+=np.mean(B*C)/24
    return out

def phi(x):return exp(-x*x/2)/sqrt(2*pi)
def moments(l,r,n):
    def boundary(x,k):return 0. if not np.isfinite(x) else x**k*phi(x)
    M=[ndtr(r)-ndtr(l),phi(l)-phi(r)]
    for k in range(2,n+1):M.append(boundary(l,k-1)-boundary(r,k-1)+(k-1)*M[k-2])
    return np.array(M[:n+1])

def gate_integral(c,b,cut=10.):
    def roots(off):
        v=c.copy();v[0]-=off
        return [float(t.real)for t in np.polynomial.polynomial.polyroots(v)if abs(t.imag)<1e-7 and -cut<t.real<cut]
    ends=sorted(set([-cut,cut]+roots(-b)+roots(0)+roots(b)))
    val=0.;prob=0.
    for l,r in zip(ends[:-1],ends[1:]):
        f=np.polynomial.polynomial.polyval((l+r)/2,c)
        if abs(f)>=b:continue
        M=moments(l,r,len(c)-1);prob+=M[0]
        val+=b*M[0]-np.sign(f)*c@M
    return val,prob,ends

def main():
 for amp in (2.,6.,12.):
    x=state(amp,.41);V,G,F=model(x);a=x-h*G+np.sqrt(2*h)*state(6.,.37)
    b=np.sqrt(2*h)*ebasis((2,2,1))[0]
    c=polynomial(x,a,b)
    for t in [-4,-1,0,1,4]:
        y=a+t*b;U,H,_=model(y)
        true=V-U+logq(y-h*H,x)-logq(x-h*G,y)
        assert abs(true-np.polynomial.polynomial.polyval(t,c))<2e-10
    for eps in (1e-4,1e-3,1e-2):
        val,prob,ends=gate_integral(c,eps)
        check=quad(lambda t:max(0,eps-abs(np.polynomial.polynomial.polyval(t,c)))*phi(t),-10,10,points=ends[1:-1],epsabs=1e-13)[0]
        assert abs(val-check)<3e-12
        print('amp',amp,'gate band',eps,'Gaussian band probability',prob,'signed kink integral',val,'quad',check,'root pieces',len(ends)-1,'outer tail fee',2*ndtr(-10)*eps)
if __name__=='__main__':main()
