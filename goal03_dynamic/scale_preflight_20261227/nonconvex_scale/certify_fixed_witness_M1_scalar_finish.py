"""Assemble exact targeted M1 conditional/resolvent and certify fixed scalar dual residual."""
from certify_fixed_witness_M1_exact import *
from scipy.sparse import load_npz
from math import isqrt
from certify_quartic_dual_sparse import qnew,vnew,dv
from quartic_camera_stationarity_basis import canon
from physical_quartic_batch_tangent import Basis
from fractions import Fraction as F
def run27():
    t=time.time();files=sorted(dst.glob('w*.json'))
    if len(files)!=6:print('incomplete',len(files),flush=True);return
    C={};CB={}
    for p in files:
       z=json.loads(p.read_text())
       for w,l,h in z['C']:addto(C,tuple(w),(l,h))
       for w,l,h in z['CB']:addto(CB,tuple(w),(l,h))
    keys0=np.array(M.keys);rot=np.array([[M.idx[tuple(k)]for k in keys0[:,p]*s]for p in permutations(range(3))for s in product([-1,1],repeat=3)])
    @lru_cache(maxsize=250000)
    def orb(w):
       o={tuple(sorted(g[list(w)]))for g in rot};return min(o),len(o)
    B=Basis();a={tuple((tuple(k),i)for k,i in x):j for j,x in enumerate(B.orbits)};W=Duhamel(RefChain(.001));weights=defaultdict(R)
    for modes,pat,w in W.weights:
       k,s=canon([tuple(i)for i in modes],list(map(int,pat)))
       if s:weights[a[k]]+=2*R(w)*s
    for j,v in weights.items():
       ix=tuple(sorted(M.idx[tuple(k)]for k in B.W[j]));tt=B.T[j];rr=B.R[j]
       # exp weighted rates for original ordered slots
       ori=[M.idx[tuple(k)]for k in B.W[j]]
       e1=expr(sum(qi[k]*int(t)for k,t in zip(ori,tt)),1);e2=expr(sum(qi[k]*int(t)for k,t in zip(ori,rr)),1)
       p=scale(minus(e1,e2),I(v/(2*sum(QQ[k]for k in ix))))
       for u,c in actC(ix):addto(C,orb(u)[0],scale(p,c))
    zero=C.pop((),ZERO);assert zero[0]<=0<=zero[1],zero;print('C constant interval',zero,'psi orbits',len(C),flush=True)
    for j,(w,a) in enumerate(C.items()):
       p=divr(a,sum(QQ[k]for k in w))
       for u,c in actB(w):addto(CB,orb(u)[0],scale(p,c))
       if j%500==0:print('Bpsi',j,len(C),len(CB),'elapsed',time.time()-t,flush=True);actB.cache_clear()
    print('M1 complete orbit',len(CB),flush=True)
    # convert to comparison Wick basis, signed orbit sums
    @lru_cache(maxsize=25000)
    def conv(w):
       if not w:return (((),ONE),)
       i=w[0];rr=w[1:];z={}
       for u,c in conv(rr):addto(z,(i,)+u,c)
       for j,k in enumerate(rr):
          if i+k==N-1:
             for u,c in conv(rr[:j]+rr[j+1:]):addto(z,u,scale(c,I(dv[i])))
       return tuple(z.items())
    P={}
    for j,(w,a) in enumerate(CB.items()):
       for u,c in conv(w):addto(P,orb(u)[0],scale(a,c))
       if j%100000==0:print('convert',j,len(CB),len(P),'elapsed',time.time()-t,flush=True)
    # Independently outward normalize orbit coefficients and compare against fixed dyadic D trial.
    z=np.load(here/'quartic_dual_galerkin_D_index.npz')['codes'];index={(int(r),int(c)):i for i,(r,c) in enumerate(z)}
    def code(w):return sum(k*N**(len(w)-1-i)for i,k in enumerate(w))
    vec=np.zeros(len(z));err2=0;missing=0
    for w,a in P.items():
       i=index.get((len(w),code(w)),-1);_,m=orb(w)
       mass=R(1,m)*__import__('math').prod(R(factorial(n),1)/qnew[k]**n for k,n in Counter(w).items())
       s=isqrt(mass.numerator*D*D//mass.denominator);r=scale(a,(s,s+1));c=float(R(r[0]+r[1],2*D));qv=I(R(c));e=max(abs(r[0]-qv[1]),abs(r[1]-qv[0]))
       if i==-1:missing+=1;e=max(abs(r[0]),abs(r[1]))
       else:vec[i]=c
       err2+=e*e
    err=R(isqrt(err2)+1,D);Dmat=load_npz(here/'quartic_dual_galerkin_D.npz');cf=np.load(here/'fixed_witness_joint_dual_projection.npz')['M1v']
    f=Dmat@cf;res=vec-f;rn=float(np.linalg.norm(res));cn=float(np.linalg.norm(cf))
    eD=R(41,10**14);U=R(1,10**12);cnup=R(str(cn*1.000001+1e-15));ar=R(str(rn*1.000001+1e-12));normup=ar+err+eD*cnup+U*2500*cnup+U*(R(str(np.linalg.norm(vec)))+2500*cnup)
    fac=R(508,1000)*R(17655,10000) # sqrt(3.116814)<1.7655
    out=dict(scope='strict scalar canonical fixed witness M1 dual residual fee, physical higher insertion remainder/source unpriced',C_constant_interval=[str(x)for x in zero],C_orbits=len(C),M1_orbits=len(P),missing_orbits=missing,coefficient_error_upper=str(err),reference_residual_numeric=rn,reference_residual_upper=str(normup),physical_scalar_fee_upper=str(fac*normup),physical_scalar_fee_upper_display=float(fac*normup),elapsed=time.time()-t)
    (here/'certify_fixed_witness_M1_scalar_finish.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run27()
