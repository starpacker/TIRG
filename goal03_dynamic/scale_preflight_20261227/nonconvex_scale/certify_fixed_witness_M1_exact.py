"""Outward fixed-point targeted canonical witness M1.
Atomic per-witness conditional CB/C/psi1 orbit receipts, no true higher-order remainder."""
from certify_quartic_gaussian_weak import *
from certify_quartic_dual_sparse import exact_C,qold,vold,oldmass
from quartic_camera_stationarity_basis import canon
from fixed_witness_duhamel import Duhamel,RefChain
from itertools import permutations,product
from pathlib import Path
from multiprocessing import Pool
import os,gc
here=Path(__file__).resolve().parent;dst=here/'M1_scalar_interval';dst.mkdir(exist_ok=True)
QQ=tuple(qold);VV=tuple(vold);C_SHIFT=R(206,5)
# All interval operations imported from independent rational weak-Gaussian evaluator, grid D=1e32.
def addto(d,w,c):
    if c==(0,0):return
    if w in d:d[w]=plus(d[w],c)
    else:d[w]=c
@lru_cache(maxsize=12000)
def actC(w):
    p=exact_C(w,QQ,VV,oldmass) # scale 1e36; down-convert outward to 1e32
    return tuple((u,(v[0]//10000,-(-v[1]//10000)))for u,v in p.items()if v!=(0,0))
@lru_cache(maxsize=12000)
def actB(w):
    p=defaultdict(R)
    for i,k in enumerate(w):
        rr=w[:i]+w[i+1:]
        if k==i0:p[rr]+=sum((int(K[j])-C_SHIFT/2)*VV[j]for j in range(N))-C_SHIFT
        for n in range(min(2,len(rr))+1):
            for sel in combinations(range(len(rr)),n):
                tar=keys[k]
                for a in sel:tar=add(tar,keys[rr[a]])
                ext=tuple(rr[a]for a in range(len(rr))if a not in sel)
                pref=R(factorial(2),factorial(2-n))*__import__('math').prod(VV[rr[a]]for a in sel)
                if n==0:opts=pairs(tar)
                elif n==1:
                    z=ks.get(tar,-1);opts=(((z,),1),)if z>=0 else ()
                else:opts=(((),1),)if tar==(0,0,0)else ()
                for u,m in opts:
                    full=u+tuple(N-1-rr[a]for a in sel);cc=(sum(int(K[j])for j in full)-int(K[k])-C_SHIFT)/2
                    p[tuple(sorted(u+ext))]+=pref*m*cc
    return tuple((u,I(v))for u,v in p.items()if v)
def step(P,d):
    if not d:return P
    Q=[{}for _ in range(4)]
    for l,p in enumerate(P):
       for w,v in p.items():
          a=rt(w);addto(Q[l],w,scale(v,expr(a,d)))
          if l==0:
             for k,(op,op2) in enumerate([(actC,actB),(actB,actC)],1):
                for u,c in op(w):
                   b=rt(u);v1=scale(v,c);addto(Q[k],u,scale(v1,kr(tuple(sorted((a,b))),d)))
                   for z,cc in op2(u):addto(Q[3],z,scale(scale(v1,cc),kr(tuple(sorted((a,b,rt(z)))),d)))
          elif l in [1,2]:
             op=actB if l==1 else actC
             for u,c in op(w):addto(Q[3],u,scale(scale(v,c),kr(tuple(sorted((a,rt(u)))),d)))
    return Q
def monomial(ix,ts):
    P=[{():ONE},{},{},{}];prev=max(ts,default=0)
    for t in sorted(set(ts),reverse=True):
       P=step(P,prev-t)
       for k,s in zip(ix,ts):
          if s!=t:continue
          out=[]
          for p in P:
             z={}
             for w,v in p.items():
                for u,c in mr(w,k):addto(z,u,scale(v,I(c)))
             out.append(z)
          P=out
       prev=t
    return step(P,prev)
def worker(row):
    j,orbit,coeff=row;t0=time.time();f=dst/f'w{j:03d}.json'
    if f.exists():return j,'existing'
    ix=tuple(ks[tuple(k)]for k,t in orbit);times=[int(t)for k,t in orbit];poly=[{}for _ in range(2)]
    mons=defaultdict(lambda:ZERO)
    for ts,sign in [(times,R(1,2)),([max(times)-t for t in times],R(-1,2))]:
       sign*=coeff
       def push(k,t,v):
          a=tuple(sorted(zip(t,k),reverse=True));key=(tuple(k for t,k in a),tuple(t for t,k in a));mons[key]=plus(mons[key],v)
       push(ix,ts,I(sign))
       for a,b in combinations(range(4),2):
          if ix[a]+ix[b]!=N-1:continue
          rest=[k for k in range(4)if k not in [a,b]]
          cov=scale(expr(rt((ix[a],)),abs(ts[a]-ts[b])),I(-sign*VV[ix[a]]))
          push([ix[k]for k in rest],[ts[k]for k in rest],cov)
    for nr,((ix,ts),c) in enumerate(mons.items()):
       if c==ZERO:continue
       P=monomial(ix,ts)
       for l,P0 in enumerate([P[1],P[3]]):
          for w,v in P0.items():addto(poly[l],w,scale(c,v))
       print('witness',j,'term',nr+1,len(mons),'words',len(poly[0]),len(poly[1]),'elapsed',time.time()-t0,flush=True)
    # orbit average now; preserve all signed interval coefficients.
    from collections import Counter
    kk=np.array(M.keys);rot=np.array([[M.idx[tuple(k)]for k in kk[:,p]*s]for p in permutations(range(3))for s in product([-1,1],repeat=3)])
    def canonpoly(p):
        out={}
        for r in sorted(set(map(len,p))):
            ws=[w for w in p if len(w)==r]
            if not r:
                out[()]=p[()];continue
            for i in range(0,len(ws),256):
                ww=ws[i:i+256];W=np.array(ww);Z=np.sort(rot[:,W],axis=-1);code=np.min(Z@(np.int64(N)**np.arange(r-1,-1,-1,dtype=np.int64)),axis=0)
                for w,k in zip(ww,code):
                    a=[];k=int(k)
                    for _ in range(r):k,z=divmod(k,N);a.append(z)
                    addto(out,tuple(a[::-1]),p[w])
        return [[list(w),v[0],v[1]]for w,v in out.items()]
    out={'index':j,'coeff':str(coeff),'C':canonpoly(poly[0]),'CB':canonpoly(poly[1]),'elapsed':time.time()-t0}
    tmp=f.with_suffix('.tmp');tmp.write_text(json.dumps(out,separators=(',',':')));tmp.replace(f)
    return j,len(out['C']),len(out['CB']),out['elapsed']
def run26():
    B=json.loads((here/'quartic_camera_stationarity_basis.json').read_text())['orbits'];index={tuple((tuple(k),i)for k,i in x):j for j,x in enumerate(B)};W0=Duhamel(RefChain(.001));v=defaultdict(R)
    for modes,pat,w in W0.weights:
       k,s=canon([tuple(i)for i in modes],list(map(int,pat)))
       if s:v[index[k]]+=2*R(w)*s
    todo=[(j,B[j],c)for j,c in v.items()if c and not (dst/f'w{j:03d}.json').exists()]
    print('tasks',[(j,str(c))for j,b,c in todo],flush=True)
    with Pool(int(os.environ.get('TIRG_PROCS',3)),maxtasksperchild=1)as pool:
      for r in pool.imap_unordered(worker,todo,chunksize=1):print('completed',r,flush=True)
if __name__=='__main__':run26()
