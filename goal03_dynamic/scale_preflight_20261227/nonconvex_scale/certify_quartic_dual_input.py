"""Outward exact-rational reference M0 coefficient audit.
This bounds numerical input; it does not certify physical M-M0."""
from quartic_joint_first_error_operator import *
from fractions import Fraction as F
from certify_passive_path_density import ex
from functools import lru_cache
from math import factorial,prod
D=10**36
def I(x):
    x=F(x);v=x.numerator*D;return (v//x.denominator,-((-v)//x.denominator))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v)//D,-(-max(v)//D)
def sub(a,b):return a[0]-b[1],a[1]-b[0]
@lru_cache(None)
def expi(x):
    lo,hi=ex(x);return I(lo)[0],I(hi)[1]
@lru_cache(None)
def intg(qi,t,paired,unpaired,Qb):
    ti=F(t,250);pt=[(F(a,500),F(j,250))for a,j in paired];ut=[(F(a,500),F(j,250))for a,j in unpaired]
    qi=F(qi,500);Qb=F(Qb,500)
    cuts=sorted(set([F(0),ti]+[j for a,j in pt if 0<j<ti]));ans=(0,0);fixed=-qi*ti-sum(a*j for a,j in ut)
    for lo,hi in zip(cuts,cuts[1:]):
        mid=(lo+hi)/2;beta=qi-Qb;const=fixed
        for a,j in pt:
            if mid<j:beta+=a;const-=a*j
            else:beta-=a;const+=a*j
        if beta==0:val=mul(expi(const),I(hi-lo))
        else:val=mul(sub(expi(const+beta*hi),expi(const+beta*lo)),I(1/beta))
        ans=add(ans,val)
    return ans
def run7():
    t=time.time();ws,A,rot,L=run();B=Basis();keys=np.asarray(M.keys);exactq=[int(round(x*500))for x in q]
    qi=list(map(lambda x:F(x,500),exactq));v=[1/x for x in qi];cf=F(206,5);index={w:i for i,w in enumerate(ws)}
    cache={}
    def orb(w):
        if w in cache:return cache[w]
        s={tuple(sorted(g[list(w)]))for g in rot};a=min(s)
        for z in s:cache[z]=a
        return a
    nmiss=0;missing=0;maxerr=F(0);maxwidth=0;count=0;maxcoef=0;sqerr=0
    for j,(W,T,R) in enumerate(zip(B.W,B.T,B.R)):
        ix=[M.idx[tuple(k)]for k in W];out=defaultdict(lambda:(0,0))
        for ts,sgn in [(T,F(1,2)),(R,F(-1,2))]:
            for i,ki in enumerate(ix):
                if not ts[i]:continue
                rem=[k for k in range(4)if k!=i]
                for nc in range(3):
                    for sel in combinations(rem,nc):
                        oth=[k for k in rem if k not in sel];target=tuple(keys[ki]+sum((keys[ix[k]]for k in sel),np.zeros(3,int)));ext=tuple(ix[k]for k in oth)
                        pref=sgn*F(factorial(2),factorial(2-nc))*prod(v[ix[k]]for k in sel);paired=tuple((exactq[ix[k]],int(ts[k]))for k in sel);unpaired=tuple((exactq[ix[k]],int(ts[k]))for k in oth)
                        for wd,m in words(2-nc,target):
                            full=wd+tuple(N-1-ix[k]for k in sel);coef=(sum(F(int(K[k]))for k in full)-int(K[ki])-cf)/2
                            iv=mul(I(pref*m*coef),intg(exactq[ki],int(ts[i]),paired,unpaired,sum(exactq[k]for k in wd)))
                            w=orb(tuple(sorted(wd+ext)));out[w]=add(out[w],iv)
        p=mul(sub(expi(-sum(qi[k]*int(tt)/250 for k,tt in zip(ix,T))),expi(-sum(qi[k]*int(tt)/250 for k,tt in zip(ix,R)))),I(1/(2*sum(qi[k]for k in ix))))
        for i,ki in enumerate(ix):
            rem=[k for k in range(4)if k!=i]
            for nc in range(3):
                for sel in combinations(rem,nc):
                    oth=[k for k in rem if k not in sel];target=tuple(keys[ki]+sum((keys[ix[k]]for k in sel),np.zeros(3,int)));ext=tuple(ix[k]for k in oth)
                    pref=F(factorial(2),factorial(2-nc))*prod(v[ix[k]]for k in sel)
                    for wd,m in words(2-nc,target):
                        full=wd+tuple(N-1-ix[k]for k in sel);coef=(sum(F(int(K[k]))for k in full)-int(K[ki])-cf)/2
                        w=orb(tuple(sorted(wd+ext)));out[w]=add(out[w],mul(p,I(pref*m*coef)))
        for i in np.flatnonzero(A[:,j]):
            assert ws[i] in out,(j,ws[i])
        for w,z in out.items():
            old=F(float(A[index[w],j]))if w in index else F(0)
            err=max(abs(F(z[0],D)-old),abs(F(z[1],D)-old));maxerr=max(maxerr,err);sqerr+=float(err)**2;maxwidth=max(maxwidth,z[1]-z[0]);maxcoef=max(maxcoef,abs(z[0]),abs(z[1]));count+=1
            if w not in index:nmiss+=1;missing=max(missing,abs(z[0]),abs(z[1]))
        if j%100==0:print('coeff columns',j+1,'exp cache',expi.cache_info().currsize,'elapsed',time.time()-t,flush=True)
    out=dict(scope='outward rational reference M0 orbit coefficient comparison; model/physical discrepancy not bounded',n=len(ws),n_columns=A.shape[1],count=count,missing_count=nmiss,missing_absolute_upper=float(F(missing,D)),max_interval_width=float(F(maxwidth,D)),max_absolute_float_difference=float(maxerr),max_coeff_abs=float(F(maxcoef,D)),float_error_frobenius_diagnostic=float(np.sqrt(sqerr)),exp_cache=expi.cache_info().currsize,elapsed=time.time()-t)
    (here/'certify_quartic_dual_input.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run7()
