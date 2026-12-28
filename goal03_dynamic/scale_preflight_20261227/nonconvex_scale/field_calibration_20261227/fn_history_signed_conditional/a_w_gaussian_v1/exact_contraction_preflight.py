"""Actual symmetrized Fourier tensor charge-block contractions (floating preflight).
No simulated physics. Avoid raw neutral quintic N^4 enumeration."""
import json,time,numpy as np
from gaussian_chaos_nominal import *
# ordered pairs all q,l, grouped by sum charge in [-2R,2R]^3
pi,pj=np.indices((n,n));pi=pi.ravel();pj=pj.ravel();ps=qsum.reshape(-1,3)
L=4*R+1;rad=2*R
def ix(k):v=k+rad;return (v[...,0]*L+v[...,1])*L+v[...,2]
piS=ix(ps);sort=np.argsort(piS,kind='stable');ss=piS[sort];cuts=np.r_[0,np.flatnonzero(np.diff(ss))+1,len(ss)]
groups={int(ss[a]):sort[a:b]for a,b in zip(cuts[:-1],cuts[1:])};weight=var[pi]*var[pj]
# For t lookup single mode variance with dense array padding.
s_pad=dense(var,keys,3*R);radpad=3*R
def s_at(z):return s_pad[tuple((z+radpad).reshape(-1,3).T)].reshape(z.shape[:-1])
# s_at argument t-q-l may extend 4R, use robust padding
s_pad=dense(var,keys,4*R);radpad=4*R
def contraction4(c):
 norm=0.;contract2=0.;single=np.zeros(n)
 for val,I in groups.items():
  target=ps[I[0]];J=groups[int(ix(-target))];i,j=pi[I],pj[I];k,l=pi[J],pj[J]
  f=(c[i,j,None]+c[k,l][None,:]+c[i[:,None],k[None,:]]+c[i[:,None],l[None,:]]+c[j[:,None],k[None,:]]+c[j[:,None],l[None,:]])/6
  f*=np.sqrt(weight[I,None]*weight[J][None,:]);G=f@f.T;di=np.diag(G)
  norm+=di.sum();contract2+=np.sum(G*G);np.add.at(single,i,di)
 assert np.allclose(single.sum(),norm,rtol=1e-10)
 return norm,float(np.dot(single,single)),float(contract2)
def triple_moments(c):
 z0=np.zeros(L**3);zS=z0.copy();zS2=z0.copy();zSN=np.zeros((L**3,n))
 cpair=c[pi,pj]
 for a,k in enumerate(keys):
  tt=ps+k;ok=np.all(abs(tt)<=rad,axis=1);t=ix(tt[ok]);ws=var[a]*weight[ok]
  v=cpair[ok]+c[pi[ok],a]+c[pj[ok],a]
  z0+=np.bincount(t,weights=ws,minlength=L**3);zS+=np.bincount(t,weights=ws*v,minlength=L**3);zS2+=np.bincount(t,weights=ws*v*v,minlength=L**3)
  zSN[:,a]=3*np.bincount(t,weights=ws*v,minlength=L**3)
 return z0,zS,zS2,zSN
def contraction5(c):
 z0,zS,zS2,zSN=triple_moments(c);norm=0.;contract2=0.;single=np.zeros(n)
 vv=var[:,None]*var[None,:]
 for val,I in groups.items():
  target=-ps[I[0]];t=int(ix(target));i,j=pi[I],pj[I];A=c[i,j];F=c[i]+c[j]
  ZN=3*var*lookup(conv[2],target-keys)
  ZNN=6*vv*s_at(target-qsum)
  ZNN[np.arange(n),np.arange(n)]+=ZN
  # Covariance of count-vector of ordered triple. zSN computed directly.
  q=F@ZN;sn=F@zSN[t]
  G=(z0[t]*A[:,None]*A[None,:]+zS[t]*(A[:,None]+A[None,:])+zS2[t]+A[:,None]*q[None,:]+q[:,None]*A[None,:]+sn[:,None]+sn[None,:]+(F@ZNN)@F.T)/100
  G*=np.sqrt(weight[I,None]*weight[I][None,:]);di=np.diag(G)
  norm+=di.sum();contract2+=np.sum(G*G);np.add.at(single,i,di)
 assert np.allclose(single.sum(),norm,rtol=1e-10)
 return float(norm),float(np.dot(single,single)),float(contract2)
def report(d,norm,c1,c2):
 ratios=[x/(norm*norm)for x in ([c1,c2,c1]if d==4 else[c1,c2,c2,c1])]
 factor=3.
 for rr,ratio in enumerate(ratios,1):
  factor+=ratio*(math.comb(d,rr)**2+(math.factorial(rr)*math.comb(d,rr)**2)**2*math.factorial(2*d-2*rr)/math.factorial(d)**2)
 variance=math.factorial(d)*norm;return dict(norm=norm,contraction_ratios=ratios,factor=factor,variance=variance,L4=(factor*variance**2)**.25)
if __name__=='__main__':
 start=time.process_time();old=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json'))['roots'];before=json.load(open(OUT/'R5_AW_GAUSSIAN_CHAOS_NOMINAL.json'))['rows'];rows=[]
 for i,a in enumerate(old):
  c=coeff_matrix(np.asarray(a['beta']));f4=report(4,*contraction4(c));print('R5',i,'f4',f4,flush=True);f5=report(5,*contraction5(c));print('R5',i,'f5',f5,flush=True)
  assert np.allclose([f4['norm'],f5['norm']],[before[i]['f4']['norm'],before[i]['f5']['norm']],rtol=1e-8,atol=1e-10)
  L4=before[i]['component_L4'][:2]+[u/2*wk(4)**.25*f4['L4'],u/6*f5['L4']]
  E=L4[0]+L4[2];O=L4[1]+L4[3];total=(E**4+6*E**2*O**2+O**4)**.25
  z=dict(held=i,f4=f4,f5=f5,component_L4=L4,parity_L4=total,transfer_a_w_RMS=np.sqrt(1.743719147264641)*total)
  print('R5',i,z,flush=True);rows.append(z)
 (OUT/'R5_AW_ACTUAL_CONTRACTION_PREFLIGHT.json').write_text(json.dumps(dict(scope='actual Wick symmetric tensor contractions, non-directed float; no physics samples',rows=rows,cpu_seconds=time.process_time()-start),indent=2)+'\n')
