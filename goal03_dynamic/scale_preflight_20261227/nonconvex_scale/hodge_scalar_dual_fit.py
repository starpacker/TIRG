"""Scalar Hodge-error Poisson trial: exact lower Wick rank, top-rank Jensen.
Numerical preflight only, no new physical simulation."""
from hodge_h1_orbit_audit import *
from scipy.sparse import vstack,hstack,csr_matrix
from scipy.sparse.linalg import lsmr
import quartic_mixed_physical_response as MP
from functools import lru_cache
m=1.75;qn=K+m;vv=1/qn;MP.v=vv;MP.cL=m-1-vv.sum()/2
def run13(extra=300):
 t=time.time();p=read_h1();keys=np.asarray(M.keys);rot=np.array([[M.idx[tuple(k)]for k in keys[:,pp]*s]for pp,s in [(pp,s)for pp in permutations(range(3))for s in product([-1,1],repeat=3)]])
 cache={};multip={}
 def canon(w):
    w=tuple(sorted(w))
    if w in cache:return cache[w]
    o={tuple(sorted(g[list(w)]))for g in rot};a=min(o)
    for u in o:cache[u]=a
    multip[a]=len(o);return a
 def wgt(w):return prod(vv[k]for k in w)*prod(factorial(a)for a in Counter(w).values())/multip[w]
 @lru_cache(None)
 def conv(w):
    if not w:return (((),1.),)
    o=defaultdict(float);i=w[0];r=w[1:]
    for u,c in conv(r):o[(i,)+u]+=c
    for j,k in enumerate(r):
      if i+k==N-1:
       for u,c in conv(r[:j]+r[j+1:]):o[u]+=c*(1/qn[i]-1/qh[i])
    return tuple(o.items())
 H=defaultdict(float);LH=defaultdict(float)
 for w,om,z in p:
    for u,c in conv(w):
      a=canon(u);H[a]+=z*c;LH[a]+=z*c*sum(qh[k]for k in w)
 R={}
 for line in (here/'hodge_r1_scalar_lower.dat').read_text().splitlines():
    q0=line.split();w=tuple(map(int,q0[3:]));R[w]=float(q0[2]);multip[w]=int(q0[1])
 # selected rank1/3, rank5 by true lower-rank metric and global h1 shape.
 low=sorted(set(R)|set(H),key=lambda w:(len(w),w));idx={w:i for i,w in enumerate(low)}
 rank5=[w for w in low if len(w)==5];ri={w:i for i,w in enumerate(rank5)};wt=np.sqrt(np.array([wgt(w)for w in low]))
 topweights={}
 hist=defaultdict(float)
 # ordered triple convolution histogram in all sums, via pairs first.
 h2=defaultdict(float)
 for i,k in enumerate(keys):
  for j,l in enumerate(keys):h2[tuple(k+l)]+=vv[i]*vv[j]
 for i,k in enumerate(keys):hist[i]=sum(vv[j]*h2[tuple(k-l)]for j,l in enumerate(keys))
 def mult(w):return factorial(len(w))/prod(factorial(a)for a in Counter(w).values())
 for w in rank5:
    z=0
    for i in set(w):
      u=list(w);u.remove(i);z+=mult(u)*prod(vv[j]for j in u)*hist[i]
    topweights[w]=np.sqrt(factorial(7)*z*(5/6)**2/(multip[w]*mult(w)**2))
 y=np.array([R.get(w,0.) for w in low])*wt;yt=np.array([H.get(w,0.)*topweights[w]for w in rank5])
 choose=sorted(rank5,key=lambda w:(R.get(w,0.)**2*wgt(w)+H.get(w,0.)**2*topweights[w]**2),reverse=True)[:extra]
 sel=[w for w in low if len(w)<=3]+choose
 I=[];J=[];V=[];It=[];Jt=[];Vt=[]
 for j,w in enumerate(sel):
    v=defaultdict(float)
    v[w]=sum(qn[k]for k in w)
    for u,c in MP.Cpass(w,5):v[canon(u)]-=c
    n0=np.sqrt(wgt(w))
    for u,c in v.items():
      assert u in idx
      I.append(idx[u]);J.append(j);V.append(c*wt[idx[u]]/n0)
    if len(w)==5:It.append(ri[w]);Jt.append(j);Vt.append(topweights[w]/n0)
    if j%50==0: print('scalar basis',j+1,len(sel),'elapsed',time.time()-t,flush=True);MP.Cpass.cache_clear()
 D0=csr_matrix((V,(I,J)),shape=(len(low),len(sel)));Dt=csr_matrix((Vt,(It,Jt)),shape=(len(rank5),len(sel)))
 # D=-L_mu h1 = r1 + (-L_gamma_H h1), exact lower. Top7 is -C3∇h1, same sign as r1.
 hcol=np.array([R.get(w,0.)+LH.get(w,0.) for w in low])*wt
 D0=hstack([D0,hcol[:,None]],format='csr');Dt=hstack([Dt,yt[:,None]],format='csr')
 D=vstack([D0,Dt],format='csr');b=np.r_[y,yt];sc=np.sqrt(np.asarray(D.power(2).sum(0)).ravel());S=D@csr_matrix((1/sc,(np.arange(len(sc)),np.arange(len(sc)))),shape=(len(sc),len(sc)))
 sol=lsmr(S,b,atol=1e-12,btol=1e-12,maxiter=2000);coef=sol[0]/sc
 d0=y-D0@coef;dt=yt-Dt@coef
 out=dict(scope='scalar actual passive Poisson residual Galerkin trial, lower rank exact algebra and top Jensen, floating not certified',n=len(sel)+1,selected_rank=dict(Counter(map(len,sel))),base_lower=float(np.linalg.norm(y)),base_top_jensen=float(np.linalg.norm(yt)),base_total=float(np.linalg.norm(b)),new_lower=float(np.linalg.norm(d0)),new_top_jensen=float(np.linalg.norm(dt)),new_total=float(np.linalg.norm(np.r_[d0,dt])),lower_Hminus1=float(np.sqrt(sum(d0[i]**2/sum(qn[k]for k in w)for i,w in enumerate(low)))),lower_Hminus2=float(np.sqrt(sum(d0[i]**2/sum(qn[k]for k in w)**2 for i,w in enumerate(low)))),mu_scalar_fee_candidate=float(np.sqrt(3.116814)*np.linalg.norm(np.r_[d0,dt])),h1_global_coefficient=float(coef[-1]),iterations=int(sol[2]),elapsed=time.time()-t)
 (here/f'hodge_scalar_dual_fit_{extra}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'hodge_scalar_dual_fit_{extra}.npz',words=np.array([list(w)+[-1]*(5-len(w))for w in sel]),rank=np.array(list(map(len,sel))),coeff=coef,scales=np.sqrt([wgt(w)for w in sel]),rot=rot);print(out,flush=True)
 wcoef={w:H.get(w,0.)*(1-coef[-1])for w in rank5}
 for j,w in enumerate(sel):
    if len(w)==5:wcoef[w]-=coef[j]/np.sqrt(wgt(w))
 with open(here/f'hodge_scalar_lower_residual_{extra}.dat','w')as f:
    for i,w in enumerate(low):f.write('%d %d %.17g %s\n'%(len(w),multip[w],d0[i]/wt[i],' '.join(map(str,w))))
 with open(here/f'hodge_scalar_top_{extra}.dat','w')as f:
    for w,z in wcoef.items():f.write('5 %d %.17g %s\n'%(multip[w],z,' '.join(map(str,w))))
if __name__=='__main__':run13(int(os.environ.get('TIRG_EXTRA',300)))
