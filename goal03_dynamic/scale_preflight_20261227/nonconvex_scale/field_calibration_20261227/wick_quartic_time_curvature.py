"""Formal one-normal-ordered-quartic insertion in actual camera geometry.
Exact finite-mode Gaussian Wick algebra; no actual nonlinear stationary acquisition."""
import itertools,math
from collections import defaultdict
from functools import lru_cache
from static_drift_moment_diagnostic import *
from static_low_current_witness import S,CLOSURE
HERE=Path(__file__).parent
def model(R):
 M=FieldStrang(R,0.,0.,H).model
 k=M.keys;K=M.K;N=M.N;opp=N-1-np.arange(N);a=K+M.m[0];cov=1/a
 base=32*R+1
 codes=[int(x[0])*base*base+int(x[1])*base+int(x[2])for x in k];idx={c:i for i,c in enumerate(codes)}
 @lru_cache(None)
 def rate(m):return float(sum(a[i]for i in m))
 @lru_cache(None)
 def neutral(m):return sum(codes[i]for i in m)==0
 @lru_cache(None)
 def pairs(p):
    return [(i,idx[p-c])for i,c in enumerate(codes)if p-c in idx]
 def tuples(p,n):
    if n==0:
        if p==0:yield ()
    elif n==1:
        if p in idx:yield (idx[p],)
    elif n==2:yield from pairs(p)
    elif n==3:
        for i,c in enumerate(codes):
            for j,l in pairs(p-c):yield (i,j,l)
 def add(out,key,v):
    if v:out[tuple(sorted(key))]+=v
 @lru_cache(maxsize=100000)
 def prod(m,n,cap):
    # Product of two Wick monomials: cross-pair contractions only.
    if not m:return {n:1.} if len(n)<=cap else {}
    x=m[0];rest=m[1:];out=defaultdict(float)
    for t,v in prod(rest,n,cap).items():
        if len(t)<cap:add(out,(x,)+t,v)
    for i,y in enumerate(n):
        if y==opp[x]:
            for t,v in prod(rest,n[:i]+n[i+1:],cap).items():add(out,t,cov[x]*v)
    return dict(out)
 def action(m,kind,cap=9,exact_degree=None):
    # V is Wick quadratic centered active, Q Wick cubic Hartree counterterm passive.
    pwr=2 if kind=='V' else 3
    for i,p in enumerate(m):
        r=m[:i]+m[i+1:]
        for h in range(min(pwr,len(r))+1):
            degree=len(r)+pwr-2*h
            if degree>cap or (exact_degree is not None and degree!=exact_degree):continue
            for ii in itertools.permutations(range(len(r)),h):
                selected=tuple(int(opp[r[j]])for j in ii);rest=tuple(z for j,z in enumerate(r)if j not in ii)
                target=codes[p]+sum(codes[r[j]]for j in ii)
                weight=math.comb(pwr,h)*math.prod(float(cov[r[j]])for j in ii)
                for t in tuples(target,pwr-h):
                    qq=selected+t
                    c=(K[qq[0]]+K[qq[1]]-K[p])/2 if kind=='V' else -1/6
                    if c:yield tuple(sorted(rest+t)),float(c*weight)
 @lru_cache(maxsize=100000)
 def lv(m):
    if len(m)!=3 or not neutral(m):return 0.
    # E0 V Wick_m / a_m
    return sum( (K[m[j]]+K[m[l]]-K[m[i]])*cov[m[j]]*cov[m[l]] for i,j,l in [(0,1,2),(1,0,2),(2,0,1)])/rate(m)
 @lru_cache(maxsize=100000)
 def lq(m):
    # E0 Q Wick_m / a_m = - product C, if neutral quartic.
    if len(m)!=4 or not neutral(m):return 0.
    return -float(math.prod(cov[i]for i in m))
 @lru_cache(maxsize=100000)
 def lvv(m):
    if len(m)not in (2,4,6)or not neutral(m):return 0.
    return sum(c*lv(w)for w,c in action(m,'V',exact_degree=3))/rate(m)
 @lru_cache(maxsize=100000)
 def lqv(m):
    # ν_QV(h) means outer Q, inner V.
    if len(m)not in (3,5,7)or not neutral(m):return 0.
    return sum(c*lq(w)for w,c in action(m,'V',exact_degree=4))/rate(m)
 @lru_cache(maxsize=100000)
 def lvq(m):
    # outer V, inner Q
    if len(m)not in (1,3,5,7)or not neutral(m):return 0.
    return sum(c*lv(w)for w,c in action(m,'Q',exact_degree=3))/rate(m)
 def product_value(A,B,kind,func,cap):
    # sum func over product A * Y B. Aggregate Wick action once to avoid duplicate contraction loops.
    total=0.
    for m,b in B:
        C=defaultdict(float)
        for t,c in action(m,kind,cap+max(len(a)for a,_ in A)):C[t]+=c*b
        for t,c in C.items():
            if not c:continue
            for f,fc in A:
                for z,v in prod(f,t,cap).items():total+=fc*c*v*func(z)
    return total
 def gamma_value(A,B,kind,func,cap):
    # Γ(A,YB)=Σ_p ∂_p A ∂_-p YB, exact complex Fourier Dirichlet.
    total=0.
    deriv=defaultdict(list)
    for m,c in A:
        for i,p in enumerate(m):deriv[int(opp[p])].append((m[:i]+m[i+1:],c))
    maxdeg=max((len(m)for p in deriv for m,_ in deriv[p]),default=0)
    for m,b in B:
        C=defaultdict(float)
        for t,c in action(m,kind,cap+maxdeg+1):C[t]+=c*b
        for t,c in C.items():
            if not c:continue
            for j,p in enumerate(t):
                for m,fc in deriv.get(p,()):
                    for z,v in prod(m,t[:j]+t[j+1:],cap).items():total+=c*fc*v*func(z)
    return total
 def direct_value(B,kind,func,cap):
    return sum(b*c*func(t)for m,b in B for t,c in action(m,kind,cap))
 def camera(cam):
    ids=[M.idx[p]for p in CAM[cam]];n=CLOSURE[cam];kk=abs(n)
    rep=tuple(sorted([ids[j]if n[j]>0 else int(opp[ids[j]])for j in range(3)for _ in range(kk[j])]))
    neg=tuple(sorted(int(opp[p])for p in rep));norm=1/np.prod(S**kk);C=[(rep,norm/2),(neg,norm/2)]
    om=np.dot(kk,a[ids]);out=[]
    for i in range(3):
        F=[(tuple(sorted((ids[i],int(opp[ids[i]])))),1/S[i]**2),((),cov[ids[i]]/S[i]**2)]
        D=1/(2*S[i]**2);alpha=2*a[ids[i]]
        psi=[(m,c*4*D*kk[i]*(alpha-om)/om)for m,c in C]
        def vres(kind,func,cap):
            return -2*(gamma_value(F,C,kind,func,cap)-gamma_value(C,F,kind,func,cap))-direct_value(psi,kind,func,cap)
        if cam=='B':
            base=vres('V',lambda m:float(not m),0)
            parts=[vres('V',lq,4),vres('Q',lv,3)]
        else:
            base=vres('V',lv,3)
            parts=[vres('V',lqv,7),vres('V',lvq,7),vres('Q',lvv,6)]
        zero=vres('Q',lambda m:float(not m),0);zero2=vres('Q',lq,4)
        assert abs(zero)<1e-7 and abs(zero2)<1e-7,(cam,i,zero,zero2)
        Ef=2*a[ids[i]]*cov[ids[i]]**2/S[i]**4;Ec=om*sum(fc*gc*prod(m,n,0).get((),0.)for m,fc in C for n,gc in C)
        scale=np.sqrt(Ef*Ec)
        out.append(dict(base=float(base),mixed_parts=[float(v)for v in parts],mixed=float(sum(parts)),normal_base=float(base/scale),normal_mixed=float(sum(parts)/scale)))
        print('R',R,cam,i,'second time derivative base',base,'mixed',parts,flush=True)
    return out
 return camera
def main():
 import sys
 for R in map(int,sys.argv[1:] or [3]):
    calc=model(R);A=calc('A');B=calc('B')
    q=json.loads((HERE/f'WICK_QUARTIC_NEUTRAL_RESPONSE_R{R}.json').read_text())['results']
    t=.004;slopes=[]
    for cam,res in [('A',A),('B',B)]:
        a=np.array([v['normal_base']for v in q[cam]])+t/2*np.array([v['normal_base']for v in res])
        d=np.array([v['normal_mixed']for v in q[cam]])+t/2*np.array([v['normal_mixed']for v in res])
        slopes.append(float(a@d/(a@a)))
    slope=slopes[0]-2*slopes[1]
    print(R,'two-term Taylor (not exact fixed gap) log susceptibility',slope,flush=True)
    (HERE/f'WICK_QUARTIC_TIME_CURVATURE_R{R}.json').write_text(json.dumps(dict(scope='formal d_doubleprime(0), first quartic insertion; two-term Taylor diagnostic at .004, not exact fixed-gap coefficient',R=R,A=A,B=B,ratio_susceptibility_two_term=slope),indent=2)+'\n')
if __name__=='__main__':main()
