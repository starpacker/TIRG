"""Outward integer-grid Gaussian moment bound for analytic targeted linear fee C·∇χ0.
All frozen weights/times rational, exponentials rigorously bracketed, no sample confidence.
Does NOT bound physical u_B−OU or omitted psi1 contribution."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial,isqrt
from collections import defaultdict,Counter
from fixed_witness_wick_resolvent import words,keys,K,N,M,Duhamel,RefChain
import json,time
from pathlib import Path
here=Path(__file__).resolve().parent
Q=[F(int(x))+F(1487,500)for x in K];Qc=[F(int(x))+F(7,4)for x in K];c=F(206,5)
G=1<<65;G2=1<<100
def floor(x):return x.numerator//x.denominator
def ceil(x):return -((-x.numerator)//x.denominator)
def grid(x):return floor(x*G),ceil(x*G)
def bracket(a,b):return floor(a*G),ceil(b*G)
def mul(a,b):
    if b==0:return (0,0)
    n,d=b.numerator,b.denominator
    l,h=a if n>=0 else a[::-1]
    return (l*n//d,-((-h*n)//d))
def add(d,k,v):
    a,b=d.get(k,(0,0));d[k]=(a+v[0],b+v[1])
def mid(a):return (a[0]+a[1])/(2*G)
@lru_cache(None)
def ex(x):
    # exp(x) exact rational bracket; evaluate positive absolute argument, then reciprocal if needed.
    y=abs(x);s=F(1);t=F(1)
    for j in range(1,100):t*=y/j;s+=t
    t*=y/100
    hi=s+t/(1-y/101)
    return (1/hi,1/s)if x<0 else(s,hi)
@lru_cache(None)
def int_exp(qi,ti,paired,unp,Qb):
    if ti==0:return (F(0),F(0))
    cut=sorted(set([F(0),ti]+[t for q,t in paired if 0<t<ti]));fixed=-qi*ti-sum(q*t for q,t in unp);lo=F(0);hi=F(0)
    for a,b in zip(cut,cut[1:]):
        beta=qi-Qb;const=fixed;mid=(a+b)/2
        for q,t in paired:
            if mid<t:beta+=q;const-=q*t
            else:beta-=q;const+=q*t
        e0=ex(const+beta*a);e1=ex(const+beta*b)
        if beta==0:r=(e0[0]*(b-a),e0[1]*(b-a))
        elif beta>0:r=((e1[0]-e0[1])/beta,(e1[1]-e0[0])/beta)
        else:r=((e1[1]-e0[0])/beta,(e1[0]-e0[1])/beta)
        lo+=r[0];hi+=r[1]
    return lo,hi
def frozen_terms():
    W=Duhamel(RefChain(.001));terms=[]
    for modes,pat,w in W.weights:
        ix=tuple(M.idx[tuple(k)]for k in modes);pat=tuple(map(int,pat));n=5-max(pat);weight=F(w)
        for shift in range(n):
            t=tuple(F(a+shift,250)for a in pat);terms.append((ix,t,weight/n));t=tuple(F(4,250)-a for a in t);terms.append((ix,t,-weight/n))
    return terms
# Build first-active response and b_c·∇ψ0, using exact frozen rational terms. 
def build_M0():
    d={};psi={}
    for ix,t,w in frozen_terms():
        e=ex(-sum(Q[j]*tau for j,tau in zip(ix,t)));fac=w/sum(Q[j]for j in ix)
        lo,hi=e if fac>=0 else e[::-1];add(psi,tuple(sorted(ix)),bracket(lo*fac,hi*fac))
        for i,ki in enumerate(ix):
            if t[i]==0:continue
            rem=[j for j in range(4)if j!=i]
            for k in range(3):
                for sel in combinations(rem,k):
                    rr=[j for j in rem if j not in sel];target=tuple(keys[ki]+sum((keys[ix[j]]for j in sel),np.zeros(3,int)));ext=tuple(ix[j]for j in rr)
                    pref=w*F(factorial(2),factorial(2-k));paired=tuple((Q[ix[j]],t[j])for j in sel);unp=tuple((Q[ix[j]],t[j])for j in rr)
                    for j in sel:pref/=Q[ix[j]]
                    for wd,m in words(2-k,target):
                        full=wd+tuple(N-1-ix[j]for j in sel);coef=(sum(int(K[j])for j in full)-int(K[ki])-c)/2
                        fac=pref*m*coef;r=int_exp(Q[ki],t[i],paired,unp,sum(Q[j]for j in wd));lo,hi=r if fac>=0 else r[::-1]
                        add(d,tuple(sorted(wd+ext)),bracket(lo*fac,hi*fac))
    # exact b_c Wick product action on psi; qref.
    for wd,a in psi.items():
        for i,ki in enumerate(wd):
            rem=wd[:i]+wd[i+1:]
            for k in range(3):
                for sel in combinations(range(len(rem)),k):
                    other=[j for j in range(len(rem))if j not in sel];target=tuple(keys[ki]+sum((keys[rem[j]]for j in sel),np.zeros(3,int)));ext=tuple(rem[j]for j in other)
                    pref=F(factorial(2),factorial(2-k))
                    for j in sel:pref/=Q[rem[j]]
                    for v,m in words(2-k,target):
                        full=v+tuple(N-1-rem[j]for j in sel);coef=(sum(int(K[j])for j in full)-int(K[ki])-c)/2
                        add(d,tuple(sorted(v+ext)),mul(a,pref*m*coef))
    # chi = OU inverse, odd means no constant.
    assert all(len(k)%2==1 for k in d)
    return {w:mul(a,1/sum(Q[j]for j in w))for w,a in d.items()},d
@lru_cache(None)
def convert(w):
    # Wick qref -> Wick qcomp, delta covariance qcomp−qref.
    if not w:return {():F(1)}
    k=w[0];rem=w[1:];out=defaultdict(F)
    for v,a in convert(rem).items():out[tuple(sorted((k,)+v))]+=a
    delta=1/Qc[k]-1/Q[k]
    for i,j in enumerate(rem):
        if k+j==N-1:
            for v,a in convert(rem[:i]+rem[i+1:]).items():out[v]+=delta*a
    return dict(out)
def convert_poly(P):
    out={}
    for w,a in P.items():
        for v,b in convert(w).items():add(out,v,mul(a,b))
    return out
def C_action(P):
    out={};cl=F(1487,500)-1-sum(1/q for q in Qc)/2
    for count,(wd,a) in enumerate(P.items()):
        for i,ki in enumerate(wd):
            rem=wd[:i]+wd[i+1:]
            for rank,coef in [(1,cl),(3,-F(1,6))]:
                for k in range(min(rank,len(rem))+1):
                    for sel in combinations(range(len(rem)),k):
                        other=[j for j in range(len(rem))if j not in sel];target=tuple(keys[ki]+sum((keys[rem[j]]for j in sel),np.zeros(3,int)));ext=tuple(rem[j]for j in other)
                        pref=coef*F(factorial(rank),factorial(rank-k))
                        for j in sel:pref/=Qc[rem[j]]
                        for v,m in words(rank-k,target):add(out,tuple(sorted(v+ext)),mul(a,pref*m))
        if count%200==199:print('terms',count+1,len(P),len(out),flush=True)
    return out
def norm(P):
    # exact Gaussian norm of Re polynomial; conjugate mode tuple. Pair coefficients before squaring.
    byrank=defaultdict(int);counts=Counter();seen=set()
    for w in P:
        if w in seen:continue
        v=tuple(sorted(N-1-j for j in w));a=P[w];b=P.get(v,(0,0));l=a[0]+b[0];h=a[1]+b[1];absmax=max(abs(l),abs(h))
        # coefficient of Re polynomial = (a+b)/2; Gaussian Wick diagonal mass.
        coeff=F(1)
        for j,num in Counter(w).items():coeff*=F(factorial(num),1)/Qc[j]**num
        mult=1 if w==v else 2;mass=F(absmax*absmax*mult,4*G*G)*coeff
        byrank[len(w)]+=ceil(mass*G2);counts[len(w)]+=mult;seen.add(w);seen.add(v)
    return dict(ranks={str(k):str(F(v,G2))for k,v in sorted(byrank.items())},counts=dict(counts),RMS_upper=sqrtup(F(sum(byrank.values()),G2)))
def orbit_norm(P):
    import numpy as np
    from itertools import permutations,product
    maps=np.array([[M.idx[tuple(np.array(k)[list(p)]*s)]for k in keys]for p in permutations(range(3))for s in product([-1,1],repeat=3)],dtype=np.int16)
    masses={};counts={}
    for d in sorted(set(map(len,P))):
        items=[(w,a)for w,a in P.items()if len(w)==d];n=len(items)
        if d==0:
            a,b=items[0][1];x=max(abs(a),abs(b));masses[d]=ceil(F(x*x,G*G)*G2);counts[d]=1;continue
        W=np.array([w for w,a in items],dtype=np.int16)
        # outward coarsen only as needed for safe signed 64-bit group sums (<=48 terms)
        sh=max(0,max(max(abs(a[0]),abs(a[1]))for w,a in items).bit_length()-54);D=1<<sh
        L=np.array([a[0]//D for w,a in items],dtype=np.int64);H=np.array([-((-a[1])//D)for w,a in items],dtype=np.int64)
        assert max(np.max(abs(L)),np.max(abs(H)))<2**55
        shift=7*np.arange(d,dtype=np.uint64);best=np.full(n,2**64-1,dtype=np.uint64);st=np.zeros(n,dtype=np.int16)
        # perform in chunks; integer operations, no rounded orbit average.
        for lo in range(0,n,65536):
            hi=min(n,lo+65536);w=W[lo:hi];b=best[lo:hi];c=st[lo:hi]
            for m in maps:
                x=np.sort(m[w],axis=1).astype(np.uint64);k=np.sum(x<<shift,axis=1,dtype=np.uint64);lt=k<b;eq=k==b
                c[:]=np.where(lt,1,c+eq);b[:]=np.minimum(b,k)
        order=np.argsort(best);key=best[order];bound=np.r_[0,np.flatnonzero(key[1:]!=key[:-1])+1];ls=np.add.reduceat(L[order],bound);hs=np.add.reduceat(H[order],bound);stab=st[order[bound]]
        assert np.all(48%stab==0) and np.max(np.diff(np.r_[bound,n]))<=48
        tot=0
        for k,a,b,c in zip(key[bound],ls,hs,stab):
            orbit=48//int(c);x=max(abs(int(a)),abs(int(b)));w=tuple((int(k)>>(7*j))&127 for j in range(d));coeff=F(1)
            for j,num in Counter(w).items():coeff*=F(factorial(num),1)/Qc[j]**num
            tot+=ceil(F(x*x*D*D,G*G*orbit)*coeff*G2)
        masses[d]=tot;counts[d]=len(bound)
        print("orbit rank",d,"groups",len(bound),flush=True)
    return dict(ranks={str(k):str(F(v,G2))for k,v in masses.items()},orbit_counts=counts,RMS_upper=sqrtup(F(sum(masses.values()),G2)))
def sqrtup(v):
    D=10**12;r=isqrt((v.numerator*D*D)//v.denominator);return float(F(r+1,D))
def run():
    t=time.time();chi,M=build_M0();print('chi',len(chi),'initial intervals',time.time()-t,flush=True);P=convert_poly(chi);Mc=convert_poly(M);print('converted',len(P),time.time()-t,flush=True)
    R=C_action(P);print('built',len(R),time.time()-t,flush=True);nr=norm(R);nm=norm(Mc);no=orbit_norm(R)
    V=sum(1/q for q in Qc);sup=ex(F(3,2)*(F(7,4)-1)**2-(F(7,4)-1)*V/2+V*V/8)[1]
    # use rational sum masses and exact density sup, no float required in upper.
    rM=F(sum(F(x)for x in nr['ranks'].values()));upper=sqrtup(rM*sup)
    out=dict(scope='exact integer grid coefficient / Gaussian moment upper for analytic C·gradχ0, true passive density comparison; remaining ψ1 and physical response differences not bounded',grid_fraction_bits=65,mref='1487/500',comparison_mass='7/4',chi_terms=len(chi),converted_terms=len(P),residual_terms=len(R),gaussian_M0=nm,gaussian_residual=nr,density_sup=float(sup),physical_L2_upper=upper,orbit_residual=no,physical_orbit_L2_upper=sqrtup(sum(F(x)for x in no['ranks'].values())*sup),elapsed=time.time()-t)
    (here/'certify_fixed_witness_linear_fee.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
 import numpy as np
 run()
