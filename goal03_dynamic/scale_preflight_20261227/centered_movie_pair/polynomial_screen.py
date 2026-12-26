"""Exact sign-lift likelihood on a specified finite exponential-Euler development law.
OU conditional hidden-reversal common coupling; no true stationary/continuum claim.
"""
import os,sys,json,time,struct,ctypes as ct,subprocess
from pathlib import Path
from collections import Counter
from math import factorial as fac
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'direct_kl_bridge/euler_development'))
from pilot_forward import q,K,N,obs,nu,realnoise,fields,modes,dot,keys
from conditional_replica import camera_operator,projection
sys.path.insert(0,str(here.parent/'visible_stein_third'))
from conditional_lift import fh,hd,O,multi,F,wc
from forms import ur
b=.824;trq=float(np.sum(1/q));G=.02
# exact coeffs in nu3 H=Psi+R3-gamma(Psi), ranks 1..3; quartic handled by Wick spatial product.
raw=[bytearray(),bytearray()]
for W,size in fh.reps():
 n=len(W)
 if n>3:continue
 k=fh.neg(W[0]);H=W[1:];d=n-1
 C=hd.e0 if d==0 else hd.e1 if d==1 else hd.g(k,*H)
 p=fh.P(k,H)
 coef=(C+p)/n*fac(n)/multi(W)
 if not coef:continue
 for I in fh.images(bytes(fh.index[x]for x in W)):
  raw[n%2]+=struct.pack('<B5s2xd',n,I,float(coef))
lib=ct.CDLL(str(here.parent/'visible_stein_third/potential_eval.so'));P=ct.c_void_p
lib.eval.argtypes=[ct.c_int,ct.c_int]+[P]*4
def part(y,k):
 y=np.ascontiguousarray(y);x=np.empty(len(y),complex)
 assert lib.eval(len(y),len(raw[k])//16,bytes(raw[k]),y.ctypes.data,q.ctypes.data,x.ctypes.data)==0
 assert np.max(abs(x.imag))<1e-10
 return x.real
def initial(y):
 yf=fields(y);A=part(y,0)-np.mean(yf**4-6*trq*yf*yf+3*trq**2,axis=(-3,-2,-1))/24;O=part(y,1)
 power=np.sum(abs(y[:,np.arange(N)!=61])**2,axis=1);out=[]
 for s in (1,-1):
  r=np.sqrt((y[:,61].real+s*b)**2/40+power);w=np.maximum(r-3.5,0)
  phi=10.25*(w**3/3+1.75*w*w)
  out.append(A+s*O-phi)
 return np.stack(out)
def oupath(x,z,dt):
 aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q)
 y=x/np.sqrt(q);out=[y.copy()]
 for dx in z:y=aa*y+bb*dx;out.append(y.copy())
 return np.stack(out)
def centered_drift(Y):
 # Y shape (step,batch,N). Reference q fixed and physical b=.824 shift.
 Fd=fields(Y);KF=fields(Y*K);sq=modes(Fd*Fd)
 D=(q-1-K-b*b/2)*Y-modes(Fd**3)/6
 O=G*(modes(Fd*KF)-.5*K*sq)-b/2*sq;O[...,61]-=b+b**3/6
 return D,O
def evalpath(y,dt):
 # forward likelihood p_sigma/OU, exact finite scheme; derivative wrt nominal conservative mass delta.
 aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q);beta=-np.expm1(-q*dt)/q
 n=len(y)-1
 Y=y[:-1];xi=(y[1:]-aa*Y)/bb
 De,Do=centered_drift(Y)
 ini=initial(Y[0]);out=[];der=[];ideal=[];logs=[];scores=[]
 for i,s in enumerate((1,-1)):
  D=De+s*Do;theta=beta/bb*D
  log=ini[i]+np.sum(dot(theta,xi)-.5*dot(theta,theta),axis=0)
  X=Y.copy();X[...,61]+=s*b
  X0=y[0].copy();X0[:,61]+=s*b
  XT=y[-1].copy();XT[:,61]+=s*b
  S0=-.5*dot(X0,X0) # derivative of unnormalized initial tilt. Common normalization cancels from posterior.
  tp=-beta/bb*X
  slope=S0+np.sum(dot(tp,xi-theta),axis=0)
  # continuous time-even multiplier with trapezoid source; numerical quadrature diagnostic only.
  # exact discrete derivative's reversal difference diagnoses timestep mismatch.
  YT=y[-1:];DeT,DoT=centered_drift(YT)
  B= D-q*Y
  BT=DeT+s*DoT-q*YT
  vals=np.concatenate([dot(X,B),dot(XT[None],BT)],axis=0)
  even=-.25*(dot(X0,X0)+dot(XT,XT))+N*.016/2+.5*dt*(vals[1:-1].sum(axis=0)+.5*(vals[0]+vals[-1]))
  p=np.exp(log);out.append(p);der.append(p*slope);ideal.append(p*even);logs.append(log);scores.append(slope+2.2)
 exact=np.column_stack([.5*(out[0]+out[1]),.5*(der[0]+der[1])+2.2*.5*(out[0]+out[1])])
 terms=[exact]
 for k in range(1,7):
  approx=np.column_stack([.5*sum(sum(l**j/fac(j)for j in range(k+1))for l in logs),.5*sum(s*sum(l**j/fac(j)for j in range(k))for l,s in zip(logs,scores))])
  terms.append(exact-approx)
 return np.stack(terms,axis=1)
def summary(v):
 # V=(outer,pairs,5 modes); squared conditional mean via off-diagonal replicas.
 n=v.shape[1];s=v.sum(axis=1);U=(s*s-np.sum(v*v,axis=1))/(n*(n-1))
 return dict(unbiased_conditional_square=U.mean(axis=0).tolist(),SE=(U.std(axis=0,ddof=1)/np.sqrt(len(U))).tolist(),probe_variance=v.var(axis=1,ddof=1).mean(axis=0).tolist(),probe_second=np.mean(v*v,axis=(0,1)).tolist())
def run(seed,outer=48,pairs=8,dt=.001):
 rng=np.random.default_rng(seed);n=round(.016/dt);A,Pc=camera_operator(dt)
 vals=[];start=time.time()
 for i in range(0,outer,4):
  B=min(4,outer-i);x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
  sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
  rows=[]
  for j in range(pairs):
   hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
   p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
   # each p evaluation uses exact sign mixture. Common hidden residual reverses only observed conditional mean.
   Y=np.concatenate([M+H,M-H,M[::-1]+H,M[::-1]-H,M[::-1]+H[::-1],M[::-1]-H[::-1]],axis=1)
   p1,p2,q1,q2,qr1,qr2=np.split(evalpath(Y,dt),6,axis=0)
   # ordinary reverse vs common hidden. Antithetic mean costs two pairs.
   naive=(p1-qr1)/2
   common=(p1-q1)/2
   naive_pair=(p1+p2-qr1-qr2)/4
   common_pair=(p1+p2-q1-q2)/4
   m=(p1+p2+q1+q2)/4
   rows.append(np.stack([naive,common,naive_pair,common_pair,m],axis=1))
  vals.append(np.stack(rows,axis=1))
  print(i+B,'elapsed',time.time()-start,flush=True)
 V=np.concatenate(vals,axis=0)
 assert np.all(np.isfinite(V))
 out=dict(scope='oracle polynomial remainder diagnostic, true projected polynomial not evaluated; finite discretized nu3 start',seed=seed,outer=outer,pairs=pairs,dt=dt,columns=['signed_density','centered_mass_derivative'],polynomial_orders=[0,1,2,3,4,5,6],results={str(i):summary(V[:,:,i])for i in range(4)},normalizer_mean=float(V[:,:,4,0,0].mean()),elapsed=time.time()-start)
 np.savez_compressed(here/f'poly_{seed}.npz',values=V)
 print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 r=[]
 for seed,dt in [(202612270456,.001),(202612270457,.0005)]:
  r.append(run(seed,32,6,dt));(here/'polynomial_screen.json').write_text(json.dumps(r,indent=2)+'\n')
