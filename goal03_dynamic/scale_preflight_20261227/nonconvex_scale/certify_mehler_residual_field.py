"""Outward binary64 ball evaluation on exact dyadic rational R3 Fourier fields.
Direct discrete convolutions, no FFT. Certifies fieldwise residual not Gibbs moment."""
import numpy as np,json
from fractions import Fraction as Rat
from pathlib import Path
from passive_mehler_jacobi import Jacobi,sample,M,K,N,i0,triad
here=Path(__file__).resolve().parent
# Error norm is |real|+|imag|. All values finite; inflate positive arithmetic with margin
# covering <= 20000 additions and division. Absolute floor covers underflow.
U=2.**-53
def up(x):return np.nextafter(np.asarray(x)*(1+2.**-30)+1e-300,np.inf)
def mag(z):return up(np.abs(np.real(z))+np.abs(np.imag(z)))
class Ball:
    def __init__(self,z,r=0):
        self.z=np.asarray(z,dtype=np.complex128);self.r=np.broadcast_to(np.asarray(r,float),self.z.shape).copy()
        assert np.all(np.isfinite(self.z)) and np.all(np.isfinite(self.r)) and np.min(self.r)>=0
    def __getitem__(self,i):return Ball(self.z[i],self.r[i])
    def __neg__(self):return Ball(-self.z,self.r)
    def __add__(self,b):
        b=B(b);return Ball(self.z+b.z,up(self.r+b.r+4*U*(mag(self.z)+mag(b.z))))
    def __sub__(self,b):return self+-B(b)
    def __mul__(self,b):
        b=B(b);a0=mag(self.z);b0=mag(b.z)
        return Ball(self.z*b.z,up(a0*b.r+b0*self.r+self.r*b.r+8*U*a0*b0))
    def sum(self):
        n=self.z.size;assert n<=20000
        return Ball(np.sum(self.z),up(np.sum(self.r)+4*n*U*np.sum(mag(self.z))))
    def reduce(self,idx,n):
        z=np.zeros(n,complex);r=np.zeros(n);a=np.zeros(n)
        np.add.at(z,idx,self.z);np.add.at(r,idx,self.r);np.add.at(a,idx,mag(self.z))
        count=np.bincount(idx,minlength=n);assert count.max()<=20000
        return Ball(z,up(r+4*count*U*a))
def B(x):return x if isinstance(x,Ball) else Ball(x)
def rational_ball(a,b=None):
    b=a if b is None else b;z=float((a+b)/2);err=max(abs(Rat(z)-a),abs(Rat(z)-b));r=np.nextafter(float(err),np.inf)
    return Ball(z,r)
def rational_vector(values):
    balls=[rational_ball(v)for v in values];return Ball(np.array([x.z.item()for x in balls]),np.array([x.r.item()for x in balls]))
q=K+3.5;Q=Ball(q);invq=rational_vector([1/Rat(float(x))for x in q]);sinds=np.rint(K/9).astype(int);ones=Ball(np.ones(N));e0=np.zeros(N);e0[i0]=1;e0=Ball(e0)
# Exact rational triad coefficients, flattened
I=[];J=[];L=[];coeff=[]
for i,(j,k)in enumerate(triad):
 for jj,kk in zip(j,k):
    I.append(i);J.append(jj);L.append(kk)
    Bi=Rat(int(K[jj]+K[kk]-K[i]),2);Bj=Rat(int(K[i]+K[kk]-K[jj]),2)
    coeff.append(-2*(Bi-Bj)/(Rat(float(q[i]))+Rat(float(q[jj]))+Rat(float(q[kk]))))
I=np.array(I);J=np.array(J);L=np.array(L);cf=rational_vector(coeff)
def act(X,V):return (cf*X[L]*V[J]).reduce(N-1-I,N)
def adj(C,w):return (cf*w[I]*C[J]).reduce(N-1-L,N)
def sums(V):return (cf*V[L]).reduce(N-1-I,N)
# exact retained and untruncated pair supports
keys=np.asarray(M.keys);lookup={tuple(k):i for i,k in enumerate(keys)};full={};aa=[];bb=[];oo=[]
for i,k in enumerate(keys):
 for j,l in enumerate(keys):
    w=tuple(k+l);idx=full.setdefault(w,len(full));aa.append(i);bb.append(j);oo.append(idx)
aa=np.array(aa);bb=np.array(bb);oo=np.array(oo);ret=np.array([full[tuple(k)]for k in keys])
cc=[];dd=[];rr=[]
for i,k in enumerate(keys):
 for j,l in enumerate(keys):
    idx=full.get(tuple(k-l),None)
    if idx is not None:cc.append(idx);dd.append(j);rr.append(i)
cc=np.array(cc);dd=np.array(dd);rr=np.array(rr)
def fullprod(A,Bb):return (A[aa]*Bb[bb]).reduce(oo,len(full))
def prod(A,Bb):return fullprod(A,Bb)[ret]
def triple(A2,Bb):return (A2[cc]*Bb[dd]).reduce(rr,N)
def C(X):
 return Ball(2.5)*X-Ball(1/6,2*U)*triple(fullprod(X,X),X)
s0=sums(invq);alpha0=Ball(2.5)-Ball(.5)*invq.sum()
nodes=json.loads((here/'certify_mehler_jacobi_nodes.json').read_text())
def evaluate(X):
 v=C(X);out=Ball(np.zeros(N))
 for row in nodes['rows']:
    p=row['p']
    for item in row['nodes']:
       u=rational_ball(*map(Rat,item['u']));wgt=rational_ball(*map(Rat,item['weight']))
       powers=[Ball(1.)]
       for _ in range(max(sinds)):powers.append(powers[-1]*u)
       e=Ball(np.array([powers[j].z.item()for j in sinds]),np.array([powers[j].r.item()for j in sinds]))
       Y=e*X;w=e*v;fw=-act(Y,w);Y2=fullprod(Y,Y)
       if p==3:
          alpha=alpha0;s=s0;Ct=alpha*Y;DCw=alpha*w;DCfw=alpha*fw
       else:
          Vu=e*e*invq;alpha=Ball(.5)*Vu.sum();s=-sums(Vu);Ct=alpha*Y-Ball(1/6,2*U)*triple(Y2,Y);DCw=alpha*w-Ball(.5)*triple(Y2,w);DCfw=alpha*fw-Ball(.5)*triple(Y2,fw)
       d=act(w,Ct)+act(Y,DCw)-s*prod(Y,w)
       a=adj(Ct,w)+DCfw-prod(Y,s*w)
       out=out+wgt*e*(d-a)
 return -out
def run():
 rng=np.random.default_rng(202612270622);X,p=sample(rng,4)
 # original sampled passive candidates rounded explicitly to exact dyadic rational fields.
 X=(np.round(X.real*2**20)+1j*np.round(X.imag*2**20))/2**20
 ref=-Jacobi(3.5).F1C_jacobi(X);rows=[]
 for x,v in zip(X,ref):
    r=evaluate(Ball(x));diff=mag(r.z-v);assert np.all(diff<=r.r), (np.max(diff),max(r.r))
    # outward norm bounds using l1 error and triangle inequality; float norm roundoff also inflated.
    nr=float(np.linalg.norm(r.z));err=float(np.linalg.norm(r.r));err=float(up(err+N*U*nr))
    lo=float(np.nextafter(max(0,nr-err),-np.inf));hi=float(np.nextafter(nr+err,np.inf))
    rows.append(dict(input_real_dyadic=(x.real*2**20).astype(int).tolist(),input_imag_dyadic=(x.imag*2**20).astype(int).tolist(),norm_interval=[lo,hi],max_component_radius=float(max(r.r)),direct_fft_max_difference=float(max(diff)),error_radius=err))
 out=dict(scope='outward fieldwise evaluation on exact dyadic Fourier states from physical passive sample, not statistical bound on Gibbs moments',seed=202612270622,proposals=p,n=len(X),dyadic_den=2**20,relative_rounding_unit=U,rows=rows)
 (here/'certify_mehler_residual_field.json').write_text(json.dumps(out,indent=2)+'\n');print([{k:v for k,v in a.items()if 'input_'not in k}for a in rows],flush=True)
if __name__=='__main__':run()
