"""Deterministic finite MH example: conditional covariance cancellation.
Not the original physical model. Explicit passive gate and rejected mass."""
import numpy as np
from itertools import product
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp
z=np.array([-1.,-.5,0.,.5,1.])
V=.7*z*z+.2*z**4
pi=np.exp(-V);pi/=pi.sum()
# Symmetric base proposal including diagonal; active tilt retains passive gate.
base=np.exp(-2*(z[:,None]-z[None,:])**2)
# make symmetric stochastic using common off-diagonal scaling
base/=base.sum(1).max()*1.2
base[np.diag_indices(5)]+=1-base.sum(1)
gate=np.minimum(1,np.exp(V[:,None]-V[None,:]))
def kernel(drive):
    proposal=base*np.exp(drive*(z[:,None]**2)*(z[None,:]-z[:,None]))
    proposal/=proposal.sum(1)[:,None]
    k=proposal*gate
    k[np.diag_indices(5)]+=1-k.sum(1)
    return k
P=kernel(0);K=kernel(.30)
assert np.max(abs(pi[:,None]*P-pi[None,:]*P.T))<1e-15
assert np.max(abs(K.sum(1)-1))<1e-15
prep=pi@K@K
# Shared observation is coarse first and last frame, and third latent is frame 1.
def coarse(x):return int(x>=2)
p=np.zeros((4,5));q=np.zeros_like(p)
for a,b,c,d in product(range(5),repeat=4):
    mass=prep[a]*K[a,b]*K[b,c]*K[c,d]
    p[2*coarse(a)+coarse(d),b]+=mass
    q[2*coarse(d)+coarse(a),c]+=mass
assert np.min(p)>0 and np.min(q)>0
nodes,weights=leggauss(180);Y=10*nodes;wy=10*weights
normal=lambda u:np.exp(-u*u/2)/np.sqrt(2*np.pi)
def eval_s(s):
    a=p[:,:,None]*normal(Y[None,None,:]-np.sqrt(s)*z[None,:,None])
    b=q[:,:,None]*normal(Y[None,None,:]-np.sqrt(s)*z[None,:,None])
    pa=a.sum(1);qb=b.sum(1);ap=a/pa[:,None,:];bp=b/qb[:,None,:]
    mu=(ap*z[None,:,None]).sum(1);m=(bp*z[None,:,None]).sum(1);u=z[None,:,None]-m[:,None,:]
    C=(bp*u*u).sum(1);Cp=(ap*(z[None,:,None]-mu[:,None,:])**2).sum(1)
    delta=mu-m;dc=Cp-C
    T=(bp*u**3).sum(1);beta=delta/C
    R=dc-T*beta
    w=ap/bp-1
    resid=(bp*(w-beta[:,None,:]*u)*u*u).sum(1)-delta*delta
    assert np.max(abs(resid-R))<1e-12
    A=dc*dc;B=2*C*delta*delta
    rho=T*T/C**3
    good=rho<1.75
    # On bad region retain A, on good region use both completed-square and A.
    bound=A.copy();bound[good]=np.minimum(A[good],2/(2-rho[good])*R[good]**2)
    err=np.max(A-B-bound)
    assert err<1e-11
    def E(x):return np.sum(pa*x*wy[None,:])
    kl=E(np.log(pa/qb));G=E(delta*delta)
    return np.array([kl,G,E(A),E(B),E(bound),E(good),err])
v0=eval_s(0);v1=eval_s(1)
ss,ws=leggauss(100)
v=np.array([eval_s((x+1)/2)for x in ss]);w=ws/2;s=(ss+1)/2
integ=lambda a:np.dot(w,a)
raw=integ((1-s)*v[:,2])
negative=integ((1-s)*v[:,3])
bound=integ((1-s)*v[:,4])
target=2*(v1[0]-v0[0])
exact=v0[1]+raw-negative
assert abs(target-exact)<1e-10
print('MH finite toy: actual rejection mass per state',np.round(1-(base*gate).sum(1),8))
print('2 incremental KL',target,'identity',exact,'error',abs(target-exact))
print('G0',v0[1],'A integral',raw,'B integral',negative,'net',raw-negative)
print('upper without B',v0[1]+raw,'joint Schur upper',v0[1]+bound,'rho<1.75 observation mass avg',integ(v[:,5]))
print('max local excess',max(v[:,6]))
