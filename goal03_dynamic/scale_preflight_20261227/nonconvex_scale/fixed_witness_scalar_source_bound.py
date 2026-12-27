"""Outward direct static scalar source bound using existing R1 population norm."""
from certify_quartic_dual_sparse import *
from math import isqrt
from fractions import Fraction as F
def run32():
    t=time.time();ws,A,rot,L=run(save=False);v=np.load(here/'fixed_witness_joint_dual_projection.npz')['v'];Z=np.load(here/'quartic_dual_galerkin_correction.npz');cf=np.load(here/'fixed_witness_joint_dual_projection.npz')['M1v'];coef=Z['coef'];a=A@v;c1=coef@a+cf;sel=[tuple(int(k)for k in w[:r])for w,r in zip(Z['words'],Z['rank'])]
    # freeze canonical dyadic coefficients c1 as estimator trial; existing M0/M1 fee proofs use c0+cM1 separately, so bound addition roundoff.
    x={};error=defaultdict(float)
    for i,w in enumerate(ws):
        iv=mul(I(F(float(a[i]))),I(1/sum(qold[k]for k in w)))
        for u,z in conv(w):
            orb={tuple(sorted(g[list(u)]))for g in rot};k=min(orb);r=mul(mul(iv,z),wt(u,len(orb)));x[k]=add(x.get(k,(0,0)),r)
    for w,c in zip(sel,c1):x[w]=add(x.get(w,(0,0)),I(F(float(c))))
    norm2=F(0)
    for w,(lo,hi)in x.items():norm2+=F(max(abs(lo),abs(hi))**2,D*D)*sum(qnew[k]for k in w)
    def up(z):
        d=10**24;return F(isqrt(z.numerator*d*d//z.denominator)+1,d)
    # input a exact A v error <= previous 1e-12 Frobenius A error times ||v||<1,
    # plus broad dot product error <1e-12*43 and v rounding 1e-16; chi grad J Frobenius<.008
    ea=F(45,10**12);egrad=F(3,100)*ea+F(18)*F(38,100000)*ea+F(1,10**12)
    nm=up(norm2)+egrad;fee=F(508,1000)*up(F(3116814,1000000))*nm
    out=dict(scope='strict direct scalar canonical source fee using true R1 L2 and audited trial gradient; actual M remainder unpriced',gradient_upper=str(nm),gradient_upper_display=float(nm),assembly_margin=str(egrad),source_fee_upper=str(fee),source_fee_upper_display=float(fee),elapsed=time.time()-t)
    (here/'fixed_witness_scalar_source_bound.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run32()
