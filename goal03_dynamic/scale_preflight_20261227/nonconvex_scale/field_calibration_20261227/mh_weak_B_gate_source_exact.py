"""Exact rational Fourier source-only conditional bound, directed square roots.
Real-even rational source fixtures; full true polynomial and Fourier covariance.
"""
from mh_hold_score_interval_line import F,I,iv,ivrat,bounds,S,Q,h,cv,sm,dot,G,force
from mh_weak_B_short_time_selection import W,tri,C
from pathlib import Path
from math import factorial
from collections import defaultdict
import json
Z0=(0,0,0);N=len(S);s2=2*h;v=s2*N;c=s2*sum(Q.values())
def mul(*a):
 r={Z0:F(1)}
 for p in a:r=cv(r,p)
 return r
def scale(a,t):return sm((a,t))
def pr(a):return {p:z for p,z in a.items() if p in S and z}
def q(a,pow=1):return {k:z*Q[k]**pow for k,z in a.items()}
def norm(a,b,k):return sum(aa*b.get(tuple(-x for x in p),0)*k.get(p,0) for p,aa in a.items())
def sqr(a):return sum(z*z for z in a.values())
def sqrt(a):assert a>=0;return iv.sqrt(ivrat(a))
ONE={Z0:F(1)}
# exact Fourier coefficients of Gaussian covariance kernels; no discretization.
K0={k:F(1) for k in S};K1=q(K0);K2=q(K0,2)
def kp(j):return mul(*([K0]*j))
def getkern(j):
 aa=scale(kp(j),factorial(j)*s2**j)
 ab=scale(mul(*([K0]*(j-1)),K1),factorial(j)*s2**j)
 bb=mul(*([K0]*(j-1)),K2)
 if j>1:bb=sm((bb,1),(mul(*([K0]*(j-2)),K1,K1),j-1))
 bb=scale(bb,factorial(j-1)*s2**j)
 pp=scale(kp(j+1),factorial(j)*s2**j)
 return aa,ab,bb,pp
KER=[getkern(j) for j in (1,2,3)]
def Wsource(x,m,f):
 damp=[1-h*(F(k)+F(17,10))for k in (9,18,45)]
 co=[C[l]*sum((damp[(l+1)%3]*damp[(l+2)%3])**j*damp[l]**(3-j)for j in range(4))/4 for l in range(3)]
 a=F(0);B=defaultdict(F);V=defaultdict(F)
 for t in tri:
  for l,r0 in enumerate(t):
   p=tuple(W[t[(l+1)%3]]);q0=tuple(W[t[(l+2)%3]]);r=tuple(W[r0]);k=co[l]/len(tri)
   xp,xq,xr=(x.get(z,0) for z in (p,q0,r));mp,mq,mr=(m.get(z,0) for z in (p,q0,r))
   a+=k*(xp*xq*mr-xr*mp*mq)
   B[r]+=k*xp*xq;B[q0]-=k*xr*mp;B[p]-=k*xr*mq
   V[p,q0]-=k*xr/2;V[q0,p]-=k*xr/2
 fn=dot(f,f);assert fn>0
 assert all(tuple(-z for z in p)!=q0 for (p,q0) in V)
 Bnorm=s2*sqr(B);Vnorm=s2**2*sqr(V);be=s2*sum(z*f.get(p,0) for p,z in B.items())**2/fn
 vf=defaultdict(F)
 for (p,q0),z in V.items():vf[p]+=z*f.get(q0,0)
 ve=s2**2*sqr(vf)/fn
 W2=a*a+Bnorm+2*Vnorm;P2=W2+be+4*ve
 return W2,P2
def derive(x):
 assert all(x.get(tuple(-z for z in p),0)==a for p,a in x.items())
 f=force(x);m=sm((x,1),(G(x),-h));M2=mul(m,m);M3=mul(M2,m);X3=mul(x,x,x);qm=q(m);qf=q(f);qqf=q(f,2)
 A0=pr(mul(f,sm((M2,1),(ONE,v))));B0=pr(sm((M3,1),(m,3*v)))
 p3=sm((f,F(1,6)),(qf,-h/12),(A0,-h/24));p2=sm((mul(f,x),-F(1,4)),(mul(f,B0),-h/24));p1=scale(qqf,-h/2)
 p0=sm((mul(f,X3),F(1,12)),(ONE,h*dot(A0,B0)/24));t=scale(f,-h/4)
 a0=sm((p0,1),(mul(p1,m),1),(mul(p2,sm((M2,1),(ONE,v))),1),(mul(p3,sm((M3,1),(m,3*v))),1),(mul(t,sm((mul(sm((M2,1),(ONE,v)),qm),1),(m,2*c))),1))
 a1=sm((p1,1),(mul(m,p2),2),(mul(sm((M2,1),(ONE,v)),p3),3),(mul(t,sm((mul(m,qm),2),(ONE,2*c))),1))
 b1=mul(t,sm((M2,1),(ONE,v)));a2=sm((p2,1),(mul(m,p3),3),(mul(t,qm),1));b2=scale(mul(t,m),2);a3=p3;b3=t
 parts=[a0.get(Z0,F(0))**2]
 for a,b,(k1,k2,k3,k4) in zip((a1,a2,a3),(b1,b2,b3),KER):
  z=norm(a,a,k1)+2*norm(a,b,k2)+norm(b,b,k3);assert z>=0;parts.append(z)
 local=sqrt(sum(parts))
 A=[scale(mul(f,m),2),f];B=[scale(sm((M2,1),(ONE,v)),3),scale(m,3),ONE]
 A4=sum(iv.sqrt(I(3))**(j+1)*sqrt(norm(a,a,KER[j][3])) for j,a in enumerate(A));B4=sum(iv.sqrt(I(3))**(j+1)*sqrt(norm(a,a,KER[j][3])) for j,a in enumerate(B));rem=ivrat(h/24)*A4*B4
 W2,P2=Wsource(x,m,f)
 env=sqrt(P2)*(local+rem)
 return dict(local2=float(sum(parts)),local_chaos_squared=[float(z)for z in parts],W2=float(W2),P2=float(P2),local=bounds(local),bilocal_remainder=bounds(rem),source_envelope=bounds(env))
def main():
 x={Z0:F(1,7)}
 for p,z in [((1,0,0),F(3,10)),((0,1,0),F(1,5)),((2,1,0),F(1,9)),((1,1,1),F(1,11)),((1,1,0),F(1,9))]:
  x[p]=z;x[tuple(-t for t in p)]=z
 from mh_weak_B_gate_source_conditional import Wsource as Wfloat,derivative
 from mh_augmented_direction_covariance import model,h as hf
 import numpy as np
 results=[]
 for factor in (F(1),F(2,3)):
  xx=scale(x,factor);r=derive(xx)
  xf=np.array([float(xx.get(tuple(p),0)) for p in W],complex);gf,ff,_=model(xf);mf=xf-hf*gf
  w,p,_=Wfloat(xf,mf,ff);pn,L,R,parts,_=derivative(xf,mf,ff)
  fenv=np.sqrt(p)*pn
  assert abs(fenv-r['source_envelope'][1])<1e-12*max(1.,abs(fenv)),(fenv,r)
  r.update(factor=float(factor),floating_crosscheck_envelope=float(fenv),floating_crosscheck_W2=float(w),floating_crosscheck_P2=float(p),floating_crosscheck_local_norm=float(L),floating_crosscheck_remainder=float(R))
  results.append(r);print(r,flush=True)
 (Path(__file__).parent/'MH_WEAK_B_GATE_SOURCE_EXACT.json').write_text(json.dumps(dict(scope='exact rational source Fourier fixtures, directed arithmetic, no population certificate',rows=results),indent=2)+'\n')
if __name__=='__main__':main()
