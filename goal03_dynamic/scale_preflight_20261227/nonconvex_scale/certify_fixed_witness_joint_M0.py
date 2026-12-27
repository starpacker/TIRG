"""Outward scalar reference residual fee for prior frozen witness, canonical time origins.
No actual physical remainder or old estimator substitution."""
from fixed_witness_joint_dual_projection import *
from fractions import Fraction as F
from scipy.sparse import load_npz
from math import isqrt
def up(x,d=20):
    n=10**d;return F(isqrt(x.numerator*n*n//x.denominator)+1,n)
def run25():
    t=time.time();B=Basis();idx={tuple((tuple(k),i)for k,i in x):j for j,x in enumerate(B.orbits)};W0=Duhamel(RefChain(.001));v=[F(0)]*427
    for modes,pat,w in W0.weights:
        k,s=canon([tuple(i)for i in modes],list(map(int,pat)))
        if s:v[idx[k]]+=2*F(w)*s
    vv=np.array(list(map(float,v)));old=np.load(here/'fixed_witness_joint_dual_projection.npz')['v'];assert np.max(abs(vv-old))<1e-15
    eV=up(sum((F(float(x))-y)**2 for x,y in zip(vv,v)))
    A=np.load(here/'quartic_joint_dual_covariance.npz')['A'];Z=np.load(here/'quartic_dual_galerkin_correction.npz');coef=Z['coef'];T=load_npz(here/'quartic_joint_dual_orbit_sparse.npz');D0=load_npz(here/'quartic_dual_galerkin_D.npz')
    a=A@vv;c=coef@a;r=-(D0@c);r[:T.shape[0]]+=T@a;rn=float(np.linalg.norm(r))
    # Audited matrices; broad IEEE bounds as in prior joint residual certificate.
    def bump(x,n=12):return F(int(np.ceil(float(x)*10**n))+2,10**n)
    V=bump(np.linalg.norm(vv));aa=bump(np.linalg.norm(a));cc=bump(np.linalg.norm(c));Amax=F(43);Tmax=F(7,1000);Dmax=F(2500);coefmax=F(38,100000);U=F(1,10**12)
    eA=F(29241,25000000000000000);eT=F(3,10**18);eD=F(41,10**14)
    ea=eA*(V+eV)+Amax*eV+U*Amax*V;ec=coefmax*ea+U*coefmax*aa
    err=eT*aa+(Tmax+eT)*ea+U*Tmax*aa+eD*cc+(Dmax+eD)*ec+U*Dmax*cc+U*(Tmax*aa+Dmax*cc)
    ru=bump(rn)*(1+F(1,10**6))+err+F(1,10**12)
    fee=F(508,1000)*up(F(3116814,1000000))*ru
    out=dict(scope='strict scalar canonical fixed witness auxiliary M0 residual fee; source and actual M1/physical remainder unpriced',weights={str(i):str(x)for i,x in enumerate(v)if x},weight_error_upper=str(eV),a_norm=float(aa),coefficient_norm=float(cc),frozen_residual_numeric=rn,assembly_error_upper=str(err),reference_residual_upper=str(ru),reference_residual_upper_display=float(ru),physical_scalar_fee_upper=str(fee),physical_scalar_fee_upper_display=float(fee),elapsed=time.time()-t)
    (here/'certify_fixed_witness_joint_M0.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run25()
