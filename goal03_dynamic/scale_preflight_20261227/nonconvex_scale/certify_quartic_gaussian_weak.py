"""Outward fixed-point certificate for all 427 Gaussian weak-g reference signed moments.
Reference only; no actual nonlinear passive weak-g claim."""
from quartic_gaussian_weak_response import *
from fractions import Fraction as R
from math import isqrt
from certify_passive_path_density import ex
D=10**32;ZERO=(0,0);ONE=(D,D);K0=list(map(int,K));qi=[int(round(x*500))for x in q];vi=[R(500,a)for a in qi]
def I(x):
    x=R(x);n=x.numerator*D;d=x.denominator
    return n//d,-(-n//d)
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def scale(a,b):
    p=[x*y for x in a for y in b];return min(p)//D,-(-max(p)//D)
def minus(a,b):return a[0]-b[1],a[1]-b[0]
def divr(a,b):
    assert b>0;b=R(b);p=a[0]*b.denominator;q=a[1]*b.denominator
    return p//b.numerator,-(-q//b.numerator)
@lru_cache(None)
def rt(w):return sum(qi[i]for i in w)
@lru_cache(maxsize=150000)
def Br(w,lim):
    out=defaultdict(R)
    for i,k in enumerate(w):
        rem=w[:i]+w[i+1:]
        if k==i0 and len(rem)<=lim:out[rem]+=sum(K0[j]*vi[j]for j in range(N))
        for j in range(min(2,len(rem))+1):
            if len(w)+1-2*j>lim:continue
            for sel in combinations(range(len(rem)),j):
                tar=keys[k]
                for a in sel:tar=add(tar,keys[rem[a]])
                ext=tuple(rem[a]for a in range(len(rem))if a not in sel)
                pref=R(1 if j==0 else 2)
                for a in sel:pref*=vi[rem[a]]
                if j==0:opts=pairs(tar)
                elif j==1:
                    z=ks.get(tar,-1);opts=(((z,),1),)if z>=0 else ()
                else:opts=(((),1),)if tar==(0,0,0)else ()
                for p,m in opts:
                    full=p+tuple(N-1-rem[a]for a in sel);co=R(sum(K0[a]for a in full)-K0[k],2)
                    if co:out[tuple(sorted(p+ext))]+=pref*m*co
    return tuple((a,I(z))for a,z in out.items()if z)
@lru_cache(maxsize=200000)
def mr(w,k):
    out=defaultdict(R);out[tuple(sorted(w+(k,)))]+=1
    for i,a in enumerate(w):
        if a+k==N-1:out[w[:i]+w[i+1:]]+=vi[k]
    return tuple(out.items())
@lru_cache(maxsize=200000)
def mgr(w,obs,lim):
    p={w:R(1)}
    for j,k in enumerate(obs):
        d=defaultdict(R)
        for a,b in p.items():
            for z,c in mr(a,k):
                if len(z)<=lim+len(obs)-j-1:d[z]+=b*c
        p=d
    return tuple((w,I(c))for w,c in p.items())
@lru_cache(maxsize=200000)
def expr(a,d):
    lo,hi=ex(-R(a*d,125000));return I(lo)[0],I(hi)[1]
@lru_cache(maxsize=200000)
def kr(rates,d):
    k=len(rates)-1;t=R(d,250);A=max(rates)
    zz=[R((A-r)*d,125000)for r in rates];zmax=max(zz)
    # Positive complete homogeneous series, all operations outward fixed point.
    # n>=64 tail ratio zmax/(n+1) <1 (rates finite). Exact bound from h_n<=binomial(n+k,k) zmax^n.
    h=[ONE]+[ZERO]*63
    for z in zz:
        j=I(z)
        for i in range(1,len(h)):h[i]=plus(h[i],scale(j,h[i-1]))
    y=ZERO
    for i,x in enumerate(h):y=plus(y,divr(x,R(factorial(i+k))))
    assert zmax<65
    rem=zmax**64/R(factorial(64)*factorial(k))/(1-zmax/65)
    y=plus(y,(0,I(rem)[1]))
    return scale(scale(expr(A,d),I(t**k)),y)
@lru_cache(maxsize=200000)
def st(w,r):
    if r==0:return ONE if not w else ZERO
    if not w or len(w)>3*r or ((len(w)+r)&1):return ZERO
    ans=ZERO
    for a,c in Br(w,3*(r-1)):ans=plus(ans,scale(c,st(a,r-1)))
    return divr(ans,R(rt(w),500))
@lru_cache(maxsize=200000)
def bck(w,groups,t,r):
    if not groups:return st(w,r)
    n=sum(len(obs)for _,obs in groups)
    if not possible(w,n,r):return ZERO
    s,obs=groups[0];d=t-s;rest=groups[1:];nleft=n-len(obs)
    def tail(u,rr):
        if not possible(u,n,rr):return ZERO
        ans=ZERO
        for w2,z in mgr(u,obs,nleft+3*rr):ans=plus(ans,scale(z,bck(w2,rest,s,rr)))
        return ans
    a=rt(w);ans=scale(expr(a,d),tail(w,r))
    if r>=1:
        for u,b in Br(w,n+3*(r-1)):
            if not possible(u,n,r-1):continue
            ru=rt(u);ans=plus(ans,scale(scale(b,kr(tuple(sorted((a,ru))),d)),tail(u,r-1)))
            if r>=2:
                for vv,c in Br(u,n+3*(r-2)):
                    if possible(vv,n,r-2):
                        ans=plus(ans,scale(scale(scale(b,c),kr(tuple(sorted((a,ru,rt(vv)))),d)),tail(vv,r-2)))
    return ans
def monr(obs,r=2):
    groups=defaultdict(list)
    for k,t in obs:groups[t].append(ks[tuple(k)])
    g=tuple((t,tuple(sorted(z)))for t,z in sorted(groups.items(),reverse=True))
    t,x=g[0];n=sum(len(z)for _,z in g[1:]);ans=ZERO
    for w,c in mgr((),x,n+3*r):ans=plus(ans,scale(c,bck(w,g[1:],t,r)))
    return ans
def work(task):
    i,o=task;t=time.time();rev=tuple((k,max(t for _,t in o)-t)for k,t in o)
    a=minus(monr(o),monr(rev));return i,a,time.time()-t
def run():
    from multiprocessing import Pool
    here=Path(__file__).resolve().parent;db=json.loads((here/'quartic_camera_stationarity_basis.json').read_text());o=[tuple((tuple(k),t)for k,t in w)for w in db['orbits']]
    order=sorted(range(len(o)),key=lambda j:(len({k for k,t in o[j]}),tuple(k for k,t in o[j]),o[j]));lim=int(os.environ.get('TIRG_ORBIT_LIMIT',len(order)));order=order[:lim]
    rows=[];t=time.time()
    with Pool(processes=int(os.environ.get('TIRG_PROCS',4)))as pool:
        for i,a,dt in pool.imap_unordered(work,[(i,o[i])for i in order],chunksize=1):
            rows.append(dict(index=i,lo=str(R(a[0],D)),hi=str(R(a[1],D)),width=float(R(a[1]-a[0],D)),seconds=dt))
            if len(rows)<=4 or len(rows)%10==0:print('progress',len(rows),len(order),'last',i,a,'wall',time.time()-t,flush=True)
            if len(rows)%10==0:(here/'certify_quartic_gaussian_weak_partial.json').write_text(json.dumps(rows)+'\n')
    rows.sort(key=lambda x:x['index']);out=dict(scope='strict formal Gaussian weak-g reference coefficient tensor, not nonlinear physical response',n=len(rows),rows=rows,max_width=max(x['width']for x in rows),elapsed=time.time()-t)
    (here/'certify_quartic_gaussian_weak.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='rows'},flush=True)
if __name__=='__main__':run()
