"""Strict first passive insertion for one prechosen single-mode signed quartic orbit.
Formal lambda*g² around auxiliary Gaussian; finite lambda error not asserted."""
from certify_quartic_gaussian_weak import *
from quartic_mixed_physical_response import triples,possible2,prodF
CR=R(1974,1000)-sum(vi)/2
@lru_cache(maxsize=25000)
def Cr(w,lim):
    out=defaultdict(R)
    for i,k in enumerate(w):
        rem=w[:i]+w[i+1:]
        for rank,coef in [(1,CR),(3,R(-1,6))]:
            for n in range(min(rank,len(rem))+1):
                if len(w)-1+rank-2*n>lim:continue
                for sel in combinations(range(len(rem)),n):
                    tar=keys[k]
                    for a in sel:tar=add(tar,keys[rem[a]])
                    ext=tuple(rem[a]for a in range(len(rem))if a not in sel)
                    pref=coef*R(factorial(rank),factorial(rank-n))
                    for a in sel:pref*=vi[rem[a]]
                    j=rank-n
                    if j==3:opts=triples(tar)
                    elif j==2:opts=pairs(tar)
                    elif j==1:
                        z=ks.get(tar,-1);opts=(((z,),1),)if z>=0 else ()
                    else:opts=(((),1),)if tar==(0,0,0)else ()
                    for p,m in opts:out[tuple(sorted(p+ext))]+=pref*m
    return tuple((w,I(c))for w,c in out.items()if c)
@lru_cache(maxsize=250000)
def st2(w,a,b):
    if not a:return st(w,b)
    if not w or not possible2(w,0,a,b):return ZERO
    z=ZERO
    for u,c in Cr(w,4*(a-1)+3*b):z=plus(z,scale(c,st2(u,a-1,b)))
    if b:
        for u,c in Br(w,4*a+3*(b-1)):z=plus(z,scale(c,st2(u,a,b-1)))
    return divr(z,R(rt(w),500))
# Special two-time orbit only; avoid general recursion and use cached terminal stationary sums.
@lru_cache(maxsize=300000)
def terminal(w,obs,a,b):
    ans=ZERO
    if possible2(w,len(obs),a,b):
        for u,c in mgr(w,obs,4*a+3*b):ans=plus(ans,scale(c,st2(u,a,b)))
    return ans
def mono2(obs,a,b):
    times=sorted(set(t for k,t in obs));assert len(times)==2 and times[0]==0
    t=times[1];early=tuple(sorted(ks[tuple(k)]for k,s in obs if s==0));late=tuple(sorted(ks[tuple(k)]for k,s in obs if s==t))
    n=len(early);ans=ZERO
    def walk(w,aa,bb,rs,co):
        nonlocal ans
        k=kr(tuple(sorted(rs)),t)if len(rs)>1 else expr(rs[0],t)
        ans=plus(ans,scale(scale(co,k),terminal(w,early,aa,bb)))
        if aa:
            for u,c in Cr(w,n+4*(aa-1)+3*bb):
                if possible2(u,n,aa-1,bb):walk(u,aa-1,bb,rs+(rt(u),),scale(co,c))
        if bb:
            for u,c in Br(w,n+4*aa+3*(bb-1)):
                if possible2(u,n,aa,bb-1):walk(u,aa,bb-1,rs+(rt(u),),scale(co,c))
    for w,c in mgr((),late,n+4*a+3*b):walk(w,a,b,(rt(w),),c)
    return ans
if __name__=='__main__':
    here=Path(__file__).resolve().parent;i=0;t=time.time()
    o=tuple((tuple(k),s)for k,s in json.loads((here/'quartic_camera_stationarity_basis.json').read_text())['orbits'][i]);rev=tuple((k,max(s for _,s in o)-s)for k,s in o)
    f=mono2(o,1,2);print('forward',f,'elapsed',time.time()-t,flush=True)
    r=mono2(rev,1,2);a=minus(f,r);print('reverse',r,'signed',a,'elapsed',time.time()-t,flush=True)
    out=dict(scope='strict single-mode first passive-drift insertion in formal Gaussian perturbation; no lambda=1 claim',orbit=i,lo=str(R(a[0],D)),hi=str(R(a[1],D)),display=[float(R(x,D))for x in a],elapsed=time.time()-t)
    (here/'certify_quartic_mixed_single.json').write_text(json.dumps(out,indent=2)+'\n')
