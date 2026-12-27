"""Outward fixed-point independent reconstruction of the auxiliary sparse dual operators.
Every omitted/retained coefficient compared to the frozen floating matrices."""
from quartic_joint_dual_gaussian_norm import *
from scipy.sparse import load_npz
from fractions import Fraction as F
from math import isqrt
import quartic_mixed_physical_response as MP
from certify_quartic_dual_input import D,I,add,mul
from functools import lru_cache
mass=F(7,4);oldmass=F(1487,500);K0=list(map(int,K));qnew=[F(k)+mass for k in K0];qold=[F(k)+oldmass for k in K0]
vnew=[1/k for k in qnew];vold=[1/k for k in qold];dv=[a-b for a,b in zip(vnew,vold)]
def div(a,b):
    assert b[0]>0
    p=[x*D for x in a];z=[x//y for x in p for y in b];zz=[-(-x//y)for x in p for y in b]
    return min(z),max(zz)
def neg(a):return -a[1],-a[0]
def scaled(a,n):return (a[0]*n,a[1]*n)if n>=0 else (a[1]*n,a[0]*n)
def exact_C(w,qv,v,m):
    p=defaultdict(lambda:(0,0));cL=m-1-sum(v)/2
    for j,k in enumerate(w):
        rem=w[:j]+w[j+1:]
        for rank,co in [(1,cL),(3,F(-1,6))]:
            for nc in range(min(rank,len(rem))+1):
                for sel in combinations(range(len(rem)),nc):
                    tar=MP.keys[k]
                    for a in sel:tar=MP.add(tar,MP.keys[rem[a]])
                    ext=tuple(rem[a]for a in range(len(rem))if a not in sel)
                    pref=I(co*F(factorial(rank),factorial(rank-nc))*prod(v[rem[a]]for a in sel))
                    r=rank-nc
                    if r==3:opts=MP.triples(tar)
                    elif r==2:opts=MP.pairs(tar)
                    elif r==1:
                        z=MP.ks.get(tar,-1);opts=(((z,),1),)if z>=0 else ()
                    else:opts=(((),1),)if tar==(0,0,0)else ()
                    for u,n in opts:
                        a=tuple(sorted(u+ext));p[a]=add(p[a],scaled(pref,n))
    return p
@lru_cache(maxsize=20000)
def conv(w):
    if not w:return (((),(D,D)),)
    p=defaultdict(lambda:(0,0));i=w[0];r=w[1:]
    for z,v in conv(r):p[(i,)+z]=add(p[(i,)+z],v)
    for j,k in enumerate(r):
        if i+k==N-1:
            for z,a in conv(r[:j]+r[j+1:]):p[z]=add(p[z],mul(a,I(dv[i])))
    return tuple(p.items())
@lru_cache(maxsize=100000)
def wt2(shells,mults,orbit):
    w=F(prod(factorial(n)for n in mults),orbit)/prod(F(k)+mass for k in shells)
    s=isqrt(w.numerator*D*D//w.denominator)
    return (s,s+1)
def wt(w,m):return wt2(tuple(sorted(K0[k]for k in w)),tuple(sorted(Counter(w).values())),int(m))
def run8(which='T'):
    t=time.time();ws,A,rot,L=run();T=load_npz(here/'quartic_joint_dual_orbit_sparse.npz').tocsc();keys=np.load(here/'quartic_joint_dual_orbit_index.npz')['codes']
    if which=='D':
        T=load_npz(here/'quartic_dual_galerkin_D.npz').tocsc();keys=np.load(here/'quartic_dual_galerkin_D_index.npz')['codes'];Z=np.load(here/'quartic_dual_galerkin_correction.npz');ws=[tuple(int(k)for k in w[:r])for w,r in zip(Z['words'],Z['rank'])]
    assert T.shape[1]==len(ws)
    index={tuple(a):i for i,a in enumerate(keys)}
    def canon(W):
        rank=len(W[0]);W=np.asarray(W,int);Z=np.sort(rot[:,W],axis=-1)
        e=Z@(np.int64(N)**np.arange(rank-1,-1,-1,dtype=np.int64));e.sort(axis=0)
        return e[0],1+np.sum(e[1:]!=e[:-1],axis=0)
    maxerr=0;errsum2=0;count=0;missing_count=0;maxmissing=0;extra_count=0;maxwidth=0
    for j,w in enumerate(ws):
        if which=='T':
            p=defaultdict(lambda:(0,0));norm=I(1/sum(qold[k]for k in w))
            for u,v in exact_C(w,qold,vold,oldmass).items():
                for z,r in conv(u):p[z]=add(p[z],mul(mul(v,r),norm))
            norm=(D,D)
        else:
            p={u:neg(v)for u,v in exact_C(w,qnew,vnew,mass).items()};p[w]=add(p.get(w,(0,0)),I(sum(qnew[k]for k in w)))
            _,m=canon([w]);norm=wt(w,int(m[0]))
        col=defaultdict(lambda:(0,0));rowmap={}
        for r in sorted(set(map(len,p))):
            assert r>0
            ww=[a for a in p if len(a)==r]
            for k in range(0,len(ww),512):
                block=ww[k:k+512];codes,multi=canon(block)
                for u,cd,m in zip(block,codes,multi):
                    k0=(r,int(cd))
                    col[k0]=add(col[k0],p[u]);rowmap[k0]=wt(u,m)
        p0=T[:,j];old=dict(zip(p0.indices,p0.data))
        for k0,pv in col.items():
            pv=div(mul(pv,rowmap[k0]),norm);idx=index.get(k0,-1)
            if idx==-1:
                missing_count+=1;maxmissing=max(maxmissing,abs(pv[0]),abs(pv[1]))
            vv=I(F(float(old.pop(idx,0.))))
            er=max(abs(pv[0]-vv[1]),abs(pv[1]-vv[0]));maxerr=max(maxerr,er);maxwidth=max(maxwidth,pv[1]-pv[0]);errsum2+=er*er;count+=1
        for k,v in old.items():
            er=max(map(abs,I(F(float(v)))));maxerr=max(maxerr,er);errsum2+=er*er;count+=1;extra_count+=1
        if j%25==0:print(which,j+1,len(ws),'entries',count,'maxerr',maxerr/D,'elapsed',time.time()-t,flush=True)
    out=dict(scope='strict interval sparse auxiliary normalized coefficient audit, physical M-M0 unpriced',matrix=which,shape=T.shape,nnz=T.nnz,entries_compared=count,omitted_orbit_count=missing_count,max_omitted_abs=float(F(maxmissing,D)),unmatched_float_count=extra_count,max_interval_width=float(F(maxwidth,D)),max_abs_error_upper=str(F(maxerr,D)),Frobenius_error_upper=str(F(isqrt(errsum2)+1,D)),Frobenius_error_upper_display=float(F(isqrt(errsum2)+1,D)),elapsed=time.time()-t)
    (here/f'certify_quartic_dual_sparse_{which}.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run8(os.environ.get('TIRG_MATRIX','T'))
