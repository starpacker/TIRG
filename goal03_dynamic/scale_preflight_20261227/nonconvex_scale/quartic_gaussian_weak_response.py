"""Gaussian weak-g reference for all actual quartic signed-moment orbits.
Scalar backward Wick expectation recursion, prune terms which cannot contract at remaining order.
Auxiliary Gaussian formal perturbation only, not true nonlinear passive weak g.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from math import factorial,expm1,exp
from pathlib import Path
import json,time,sys,os
import numpy as np
from scipy.special import roots_legendre
from active_calibration import Model
M=Model(3,[1.],1);N=M.N;K=M.K;keys=[tuple(k)for k in M.keys];i0=M.i0;q=K+2.974;v=1/q
ks={k:i for i,k in enumerate(keys)}
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
@lru_cache(None)
def pairs(target):
    out=[]
    for i,k in enumerate(keys):
        j=ks.get(sub(target,k),-1)
        if j>=i:out.append(((i,j),1 if i==j else 2))
    return tuple(out)
@lru_cache(None)
def rate(w):return round(sum(q[i]for i in w),9)
@lru_cache(maxsize=150000)
def B(w,lim):
    out=defaultdict(float)
    for i,k in enumerate(w):
        rem=w[:i]+w[i+1:]
        if k==i0 and len(rem)<=lim:out[rem]+=float(np.dot(K,v))
        for j in range(min(2,len(rem))+1):
            if len(w)+1-2*j>lim:continue
            for sel in combinations(range(len(rem)),j):
                tar=keys[k]
                for a in sel:tar=add(tar,keys[rem[a]])
                ext=tuple(rem[a]for a in range(len(rem))if a not in sel)
                pref=(1 if j==0 else 2)*float(np.prod([v[rem[a]]for a in sel]))
                if j==0:opts=pairs(tar)
                elif j==1:
                    z=ks.get(tar,-1);opts=(((z,),1),)if z>=0 else ()
                else:opts=(((),1),)if tar==(0,0,0)else ()
                for p,m in opts:
                    full=p+tuple(N-1-rem[a]for a in sel);co=(sum(K[a]for a in full)-K[k])/2
                    if co:out[tuple(sorted(p+ext))]+=pref*m*co
    return tuple((a,z)for a,z in out.items()if abs(z)>1e-20)
@lru_cache(maxsize=200000)
def mul(w,k):
    out=defaultdict(float);out[tuple(sorted(w+(k,)))]+=1.
    for i,a in enumerate(w):
        if a+k==N-1:out[w[:i]+w[i+1:]]+=v[k]
    return tuple(out.items())
@lru_cache(maxsize=200000)
def multigroup(w,obs,lim):
    p={w:1.}
    for j,k in enumerate(obs):
        d=defaultdict(float)
        for a,b in p.items():
            for z,c in mul(a,k):
                if len(z)<=lim+len(obs)-j-1:d[z]+=b*c
        p=d
    return tuple(p.items())
@lru_cache(maxsize=200000)
def f1(a,b,d):
    t=.004*d;u=min(a,b);x=abs(a-b)
    return t*exp(-u*t)if x<1e-8 else exp(-u*t)*(-expm1(-x*t))/x
nodes,weights=roots_legendre(10)
@lru_cache(maxsize=200000)
def f2(a,b,c,d):
    a,b,c=sorted((a,b,c));t=.004*d;s=(1+nodes)*t/2
    x=abs(b-c);f=s*np.exp(-min(b,c)*s)if x<1e-8 else np.exp(-min(b,c)*s)*(-np.expm1(-x*s))/x
    return float(t/2*np.dot(weights,np.exp(-a*(t-s))*f))
@lru_cache(maxsize=200000)
def stationary(w,r):
    if r==0:return float(not w)
    if not w or len(w)>3*r or ((len(w)+r)&1):return 0.
    return sum(c*stationary(a,r-1)for a,c in B(w,3*(r-1)))/rate(w)
def possible(w,n,r):return len(w)<=n+3*r and ((len(w)+n+r)&1)==0
@lru_cache(maxsize=200000)
def back(w,groups,t,r):
    """Current word at time t, next earlier groups=(time,indices), coefficient order r."""
    if not groups:return stationary(w,r)
    n=sum(len(obs)for _,obs in groups)
    if not possible(w,n,r):return 0.
    s,obs=groups[0];d=t-s;rest=groups[1:];nleft=n-len(obs)
    # If word propagated across gap, multiply earlier observations and recurse.
    def tail(u,rr):
        if not possible(u,n,rr):return 0.
        return sum(z*back(w2,rest,s,rr)for w2,z in multigroup(u,obs,nleft+3*rr))
    a=rate(w);ans=exp(-a*.004*d)*tail(w,r)
    if r>=1:
        for u,b in B(w,n+3*(r-1)):
            if not possible(u,n,r-1):continue
            ru=rate(u);ans+=b*f1(a,ru,d)*tail(u,r-1)
            if r>=2:
                for vv,c in B(u,n+3*(r-2)):
                    if possible(vv,n,r-2):
                        ans+=b*c*f2(a,ru,rate(vv),d)*tail(vv,r-2)
    return ans
def mon(obs,r=2):
    groups=defaultdict(list)
    for k,t in obs:groups[t].append(ks[tuple(k)])
    g=tuple((t,tuple(sorted(z)))for t,z in sorted(groups.items(),reverse=True))
    t,x=g[0];n=sum(len(z)for _,z in g[1:])
    return sum(c*back(w,g[1:],t,r)for w,c in multigroup((),x,n+3*r))
def signed(o):
    r=tuple((k,max(t for _,t in o)-t)for k,t in o)
    return mon(o)-mon(r)
def worker(task):
    i,o=task;t=time.time()
    a=signed(o)
    return i,a,time.time()-t
def run():
    from multiprocessing import Pool
    here=Path(__file__).resolve().parent;db=json.loads((here/'quartic_camera_stationarity_basis.json').read_text())
    o=[tuple((tuple(k),t)for k,t in word)for word in db['orbits']]
    # group single-mode first, then other actual sectors; all are original camera moments.
    order=sorted(range(len(o)),key=lambda j:(len({k for k,t in o[j]}),tuple(k for k,t in o[j]),o[j]))
    lim=int(os.environ.get('TIRG_ORBIT_LIMIT',len(order)));order=order[:lim];rows=[];t=time.time()
    with Pool(processes=int(os.environ.get('TIRG_PROCS',6)))as pool:
        for i,a,dt in pool.imap_unordered(worker,[(i,o[i])for i in order],chunksize=1):
            rows.append(dict(index=i,weak_g_signed=a,seconds=dt))
            if len(rows)<=5 or len(rows)%10==0:
                print('progress',len(rows),len(order),'last',i,a,dt,'wall',time.time()-t,flush=True)
            if len(rows)%10==0:
                (here/'quartic_gaussian_weak_response_partial.json').write_text(json.dumps(rows)+'\n')
    rows.sort(key=lambda x:x['index']);A=np.full(len(o),np.nan)
    for x in rows:A[x['index']]=x['weak_g_signed']
    out=dict(scope='Gaussian formal weak-g stationary perturbation, original camera moments; no actual nonlinear passive response',n=len(rows),n_total=len(o),rows=rows,elapsed=time.time()-t)
    if len(rows)==len(o):
        mem=np.load(here/'quartic_camera_stationarity_metric.npz');Q=mem['metric'];vref=mem['nominal_moment'];out.update(norm2=float(A@Q@A),nominal_lambda_norm2=float(vref@Q@vref),overlap=float(A@Q@vref/np.sqrt((A@Q@A)*(vref@Q@vref))),single_mode_norm2=float((A*np.array([len({k for k,t in a})==2 for a in o]))@Q@(A*np.array([len({k for k,t in a})==2 for a in o]))))
    (here/'quartic_gaussian_weak_response.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='rows'},flush=True)
if __name__=='__main__':run()
