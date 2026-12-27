"""True passive quartic drift insertion at the auxiliary Gaussian comparison:
compute order lambda*g² with exact momentum/rank-pruned Wick expectation.
lambda=1 is physical; no Taylor error claim."""
from quartic_gaussian_weak_response import *
from itertools import permutations
cL=2.974-1-sum(v)/2
@lru_cache(maxsize=20000)
def triples(target):
    o=[]
    for i,k in enumerate(keys):
        for (j,l),_ in pairs(sub(target,k)):
            if j<i:continue
            m=6//prodF((i,j,l));o.append(((i,j,l),m))
    return tuple(o)
def prodF(w):
    return __import__('math').prod(factorial(n)for n in Counter(w).values())
@lru_cache(maxsize=25000)
def Cpass(w,lim):
    out=defaultdict(float)
    for i,k in enumerate(w):
        rem=w[:i]+w[i+1:]
        for rank,coef in [(1,cL),(3,-1/6)]:
            for n in range(min(rank,len(rem))+1):
                if len(w)-1+rank-2*n>lim:continue
                for sel in combinations(range(len(rem)),n):
                    tar=keys[k]
                    for a in sel:tar=add(tar,keys[rem[a]])
                    ext=tuple(rem[a]for a in range(len(rem))if a not in sel)
                    pref=coef*factorial(rank)/factorial(rank-n)*float(np.prod([v[rem[a]]for a in sel]))
                    r=rank-n
                    if r==3:opts=triples(tar)
                    elif r==2:opts=pairs(tar)
                    elif r==1:
                        z=ks.get(tar,-1);opts=(((z,),1),)if z>=0 else ()
                    else:opts=(((),1),)if tar==(0,0,0)else ()
                    for p,m in opts:out[tuple(sorted(p+ext))]+=pref*m
    return tuple((a,z)for a,z in out.items()if abs(z)>1e-22)
@lru_cache(maxsize=250000)
def stat(w,a,b):
    if a==b==0:return float(not w)
    if not w or len(w)>4*a+3*b or ((len(w)+b)&1):return 0.
    ans=0.
    if a:ans+=sum(c*stat(W,a-1,b)for W,c in Cpass(w,4*(a-1)+3*b))
    if b:ans+=sum(c*stat(W,a,b-1)for W,c in B(w,4*a+3*(b-1)))
    return ans/rate(w)
def possible2(w,n,a,b):return len(w)<=n+4*a+3*b and ((len(w)+n+b)&1)==0
@lru_cache(maxsize=200000)
def can_match(w,groups,a,b):
    # At most 4/3 slots of the original Wick word are removed per C/B insertion;
    # each remaining original slot must contract against an opposite future observed slot.
    obs=Counter(k for _,g in groups for k in g);count=Counter(w)
    matched=sum(min(v,obs[N-1-k])for k,v in count.items())
    return len(w)-matched<=4*a+3*b
@lru_cache(maxsize=300000)
def conv3(rates,d):
    # Positive uniformization series for 4-exponential convolution.
    t=.004*d;k=len(rates)-1;A=max(rates);z=[(A-r)*t for r in rates]
    # complete homogeneous coefficients via adding each variable.
    h=[1.]+[0.]*55
    for x in z:
        for i in range(1,len(h)):h[i]+=x*h[i-1]
    return exp(-A*t)*t**k*sum(h[i]/factorial(i+k)for i in range(len(h)))
def kern(rates,d):
    if len(rates)==2:return f1(*sorted(rates),d)
    if len(rates)==3:return f2(*sorted(rates),d)
    return conv3(tuple(sorted(rates)),d)
@lru_cache(maxsize=180000)
def back2(w,groups,t,a,b):
    if not groups:return stat(w,a,b)
    n=sum(len(obs)for _,obs in groups)
    if not possible2(w,n,a,b) or not can_match(w,groups,a,b):return 0.
    s,obs=groups[0];d=t-s;rest=groups[1:];nleft=n-len(obs)
    def tail(u,aa,bb):
        if not possible2(u,n,aa,bb) or not can_match(u,groups,aa,bb):return 0.
        return sum(z*back2(w2,rest,s,aa,bb)for w2,z in multigroup(u,obs,nleft+4*aa+3*bb))
    r=rate(w);ans=exp(-r*.004*d)*tail(w,a,b)
    # Each inserted C/B, any ordered sequence with remaining budget.
    # Terminal contractions prune arbitrary high-rank polynomial words; only scalar expectation.
    def visits(word,aa,bb,rs,coef):
        nonlocal ans
        if len(rs)>1:
            ans+=coef*kern(rs,d)*tail(word,aa,bb)
        if aa:
            for u,x in Cpass(word,n+4*(aa-1)+3*bb):
                if possible2(u,n,aa-1,bb) and can_match(u,groups,aa-1,bb):visits(u,aa-1,bb,rs+(rate(u),),coef*x)
        if bb:
            for u,x in B(word,n+4*aa+3*(bb-1)):
                if possible2(u,n,aa,bb-1) and can_match(u,groups,aa,bb-1):visits(u,aa,bb-1,rs+(rate(u),),coef*x)
    visits(w,a,b,(r,),1.)
    return ans
def mon2(obs,a,b):
    groups=defaultdict(list)
    for k,t in obs:groups[t].append(ks[tuple(k)])
    g=tuple((t,tuple(sorted(z)))for t,z in sorted(groups.items(),reverse=True))
    t,x=g[0];n=sum(len(z)for _,z in g[1:])
    return sum(c*back2(w,g[1:],t,a,b)for w,c in multigroup((),x,n+4*a+3*b))
def worker2(task):
    i,o=task;t=time.time();rev=tuple((k,max(t for _,t in o)-t)for k,t in o)
    a=mon2(o,1,2)-mon2(rev,1,2)
    base=mon2(o,0,2)-mon2(rev,0,2)
    old=signed(o);err=abs(base-old)
    return i,a,err,time.time()-t
def run():
    from multiprocessing import Pool
    here=Path(__file__).resolve().parent;db=json.loads((here/'quartic_camera_stationarity_basis.json').read_text())
    o=[tuple((tuple(k),t)for k,t in word)for word in db['orbits']]
    order=sorted(range(len(o)),key=lambda j:(len({k for k,t in o[j]}),tuple(k for k,t in o[j]),o[j]))
    # spread first screen across all 427; then all if feasible
    nlim=int(os.environ.get('TIRG_ORBIT_LIMIT',len(order)));order=order if nlim==len(order)else [order[j]for j in np.linspace(0,len(order)-1,nlim).astype(int)]
    if os.environ.get('TIRG_ORBIT_INDICES'):order=list(map(int,os.environ['TIRG_ORBIT_INDICES'].split(',')))
    rows=[];t=time.time()
    with Pool(processes=int(os.environ.get('TIRG_PROCS',6)),maxtasksperchild=16)as pool:
        for i,a,e,dt in pool.imap_unordered(worker2,[(i,o[i])for i in order],chunksize=1):
            rows.append(dict(index=i,mixed_lambda_g2_signed=a,zero_lambda_check=e,seconds=dt))
            print('progress',len(rows),len(order),'last',i,a,e,dt,'wall',time.time()-t,flush=True)
            (here/'quartic_mixed_physical_response_matching_partial.json').write_text(json.dumps(rows)+'\n')
    rows.sort(key=lambda x:x['index']);out=dict(scope='first actual passive drift insertion around auxiliary OU, formal lambda*g²; not physical at lambda1 until remainder priced',n=len(rows),rows=rows,elapsed=time.time()-t,max_base_replay=max(x['zero_lambda_check']for x in rows))
    if len(rows)==len(o):
        A=np.array([x['mixed_lambda_g2_signed']for x in rows]);B0=np.array([x['weak_g_signed']for x in json.loads((here/'quartic_gaussian_weak_response.json').read_text())['rows']]);mem=np.load(here/'quartic_camera_stationarity_metric.npz');Q=mem['metric'];vref=mem['nominal_moment'];sm=A*np.array([len({k for k,t in a})==2 for a in o]);out.update(mixed_norm2=float(A@Q@A),first_order_norm2=float((A+B0)@Q@(A+B0)),nominal_lambda_norm2=float(vref@Q@vref),single_mode_mixed_norm2=float(sm@Q@sm),overlap=float((A+B0)@Q@vref/np.sqrt(((A+B0)@Q@(A+B0))*(vref@Q@vref))))
    (here/'quartic_mixed_physical_response_matching.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='rows'},flush=True)
if __name__=='__main__':run()
