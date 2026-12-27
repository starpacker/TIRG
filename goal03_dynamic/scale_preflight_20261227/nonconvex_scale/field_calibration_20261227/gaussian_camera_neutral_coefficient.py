"""Exact Gaussian OU Wick algebra for frozen camera geometry; NOT actual 3D critical dynamics.
No samples or time arrows. Used to falsify symmetry-only extra suppression claim.
"""
from static_drift_moment_diagnostic import *
from static_low_current_witness import S,CLOSURE
from functools import lru_cache
from collections import defaultdict
from itertools import combinations
HERE=Path(__file__).parent

def setup(M):
    k=M.keys;K=M.K;n=M.N;opp=n-1-np.arange(n);a=K+M.m[0];cov=1/a
    pairs={}
    for p in range(n):
        l=[M.idx.get(tuple(k[p]-q),-1)for q in k];pairs[p]=[(q,j,float((K[q]+K[j]-K[p])/2))for q,j in enumerate(l)if j>=0]
    @lru_cache(None)
    def wick(m):
        # partial pairings with ≤3 unpaired; coefficients add all distinguishable contractions
        if not m:return {():1.}
        x=m[0];rest=m[1:];out=defaultdict(float)
        for t,v in wick(rest).items():
            if len(t)<3:out[tuple(sorted((x,)+t))]+=v
        for i,y in enumerate(rest):
            if y==opp[x]:
                for t,v in wick(rest[:i]+rest[i+1:]).items():out[t]+=cov[x]*v
        return dict(out)
    def poly_wick(P):
        out=defaultdict(float)
        for m,c in P.items():
            for t,v in wick(m).items():out[t]+=c*v
        return out
    def V(P):
        out=defaultdict(float)
        for m,c in P.items():
            for k,p in enumerate(m):
                for q,l,w in pairs[p]:
                    if w:out[tuple(sorted(m[:k]+m[k+1:]+(q,l)))]+=c*w
        return out
    def multiply(P,Q):
        out=defaultdict(float)
        for m,c in P.items():
            for t,v in Q.items():out[tuple(sorted(m+t))]+=c*v
        return out
    def add(P,Q,a=1,b=1):
        out=defaultdict(float)
        for m,c in P.items():out[m]+=a*c
        for m,c in Q.items():out[m]+=b*c
        return out
    def expect_B_wick(m,center):
        if len(m)==1 and m[0]==M.i0:
            return 0. if center else sum(w*cov[q]for q,l,w in pairs[M.i0]if l==opp[q])
        if len(m)!=3:return 0.
        x=0.
        for i,p in enumerate(m):
            q,l=tuple(m[:i]+m[i+1:])
            if not np.all(k[p]+k[q]+k[l]==0):continue
            coeff=(K[q]+K[l]-K[p])/2
            x+=2*coeff*cov[q]*cov[l]
        return x
    def expect(P):return sum(c*wick(m).get((),0.)for m,c in P.items())
    def camera(cam):
        ids=[M.idx[p]for p in CAM[cam]];n=CLOSURE[cam];k0=abs(n)
        rep=tuple(sorted([ (ids[j] if n[j]>0 else int(opp[ids[j]]))for j in range(3)for _ in range(k0[j])]))
        neg=tuple(sorted(int(opp[p])for p in rep));norm=1/np.prod(S**k0);C={rep:norm/2,neg:norm/2}
        if rep==neg:C={rep:norm}
        om=np.dot(k0,a[ids]);results=[]
        for i in range(3):
            F={tuple(sorted((ids[i],int(opp[ids[i]])))):1/S[i]**2}
            D=1/(2*S[i]**2);alpha=(om-2*a[ids[i]])/(om+2*a[ids[i]]);beta=4*D*(1+alpha*(1+k0[i]))/om
            P=add(multiply(add(F,{():-beta},a=1-alpha),V(C)),multiply(C,V(F)),b=-(1+alpha))
            W=poly_wick(P)
            v0=W.get((),0.);p1=0.;p3=0.
            for mon,v in W.items():
                if len(mon) not in (1,3):continue
                tmp=v*expect_B_wick(mon,False)/sum(a[list(mon)])
                if len(mon)==1:p1+=tmp
                else:p3+=tmp
            # energy via L0 eigenvalues f centered & harmonic closure;
            Ef=2*a[ids[i]]*(expect(multiply(F,F))-expect(F)**2)
            Ec=om*expect(multiply(C,C))
            results.append(dict(i=i,coefficient_order1=float(v0),order2_uncentered=float(p1+p3),order2_centered=float(p3),order2_zero_mode=float(p1),Ef=float(Ef),Ec=float(Ec),wick_terms={str(j):sum(1 for mon,v in W.items()if len(mon)==j and abs(v)>1e-14)for j in (0,1,2,3)}))
        return results
    return camera
def main():
    out=[]
    for R in [3,4,5,6,8]:
        # same OU low rates and Fourier geometry, expanded cutoff only; no actual field calibration R6/8.
        M=FieldStrang(R,0.,0.,H).model;calc=setup(M)
        A=calc('A');B=calc('B');assert max(abs(r['coefficient_order1'])for r in A)<1e-10
        assert max(abs(r['order2_centered'])for r in B)<1e-9 # parity
        # normalize directional static skew by actual Gaussian Dirichlet energies, engineering g as declared.
        aa=np.array([M.g**2*r['order2_centered']/np.sqrt(r['Ef']*r['Ec'])for r in A])
        bb=np.array([M.g*r['coefficient_order1']/np.sqrt(r['Ef']*r['Ec'])for r in B])
        print(R,M.N,'A centered normalized',aa.tolist(),'B normalized',bb.tolist(),'A uncentered zero', [r['order2_zero_mode']for r in A],flush=True)
        out.append(dict(R=R,N=M.N,g=float(M.g),A=A,B=B,A_norm=aa.tolist(),B_norm=bb.tolist(),formal_ratio=float(np.linalg.norm(aa)/np.linalg.norm(bb)**2)))
    (HERE/'GAUSSIAN_CAMERA_NEUTRAL_COEFFICIENT.json').write_text(json.dumps(dict(scope='exact Wick algebra in Gaussian OU reference at formal perturbative order, not interacting actual TIRG, R6/8 reference algebra only, no new acquisition',results=out),indent=2)+'\n')
if __name__=='__main__':main()
