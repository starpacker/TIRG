"""Original true passive MALA proposal entropy (before common MH gate).
Exact finite-step conditional polynomial and leading actual Gibbs IBP cancellation.
Mathematical static cubature only; no physical chain draws."""
from mh_weak_B_passive_galerkin import *
from itertools import product
from collections import Counter
S=set(Wtuple);Nmode=len(W)
diff=Counter(tuple(p-q)for p in W for q in W)
dif=np.array(list(diff));cd=np.array(list(diff.values()));dcells=tuple(dif[:,i]%n for i in range(3))
# w_k = count of ordered p,q such that p+q+k in S; triple count same sum w_k
wgt=np.array([sum(tuple(p+q+k) in S for p in W for q in W) for k in W]);trip=int(sum(wgt))
assert trip==sum(wgt)
def vecdot(x,y):return np.sum((x.conj()*y).real,axis=1)
def fourier(A):return (np.fft.fftn(A,axes=(1,2,3))/N)[:,dcells[0],dcells[1],dcells[2]]
def mean(a):return np.mean(a,axis=(1,2,3))
def HS(a,b):return vecdot(a*np.sqrt(cd)[None],b*np.sqrt(cd)[None])
qsum=float(sum(Q));q2sum=float(sum(Q*Q));q3sum=float(sum(Q**3))
def coeffs(x,trace=False):
 G,f,U,quart=model(x);X=field(x);Y=field(G)
 HG=Q[None]*G+proj(X*X*Y)/2
 A=-HG+Nmode*x;B=proj(X*Y*Y)/2-Nmode*G;C=-proj(Y**3)/6
 M=fourier(X*X);R=fourier(X*Y);V=fourier(Y*Y)
 MX=mean(X*X);MR=mean(X*Y);MV=mean(Y*Y)
 HH=q2sum+qsum*MX+HS(M,M)/4
 HD=Nmode*(qsum+Nmode*MX/2)-qsum*MR-HS(M,R)/2
 DD=Nmode**3-2*Nmode*Nmode*MR+HS(R,R)
 HE=qsum*MV/2+HS(M,V)/4
 DE=Nmode*Nmode*MV/2-HS(R,V)/2;EE=HS(V,V)/4
 wx=lambda a,b:vecdot(a*np.sqrt(wgt)[None],b*np.sqrt(wgt)[None])
 C1=2*vecdot(G,A)+2*HH
 C2=vecdot(A,A)+2*vecdot(G,B)+4*HD+2*wx(x,x)
 C3=2*vecdot(A,B)+2*vecdot(G,C)+2*DD+4*HE-4*wx(x,G)+4*trip/3
 C4=vecdot(B,B)+2*vecdot(A,C)+4*DE+2*wx(G,G)
 C5=2*vecdot(B,C)+2*EE;C6=vecdot(C,C)
 # exact Gibbs expectation after canceling h² by E x·G=N and h² from E L||G||²=0
 out=np.stack((C2/4+mean(X*Y**3)/12-Nmode*vecdot(G,G)/2,C3/4-mean(Y**4)/24,C4/4,C5/4,C6/4),axis=1)
 # optional direct polynomial conditional moment comparison, using explicit chaos formula at mean m
 if trace:
  m=x-h*G;gm,_,_,_=model(m);Ym=field(m);s=2*h
  HD2=q2sum+qsum*(mean(Ym*Ym)+s*Nmode)+HS(fourier(Ym*Ym),fourier(Ym*Ym))/4+s*Nmode*Nmode*mean(Ym*Ym)/2+s*s*Nmode**3/4
  eq=vecdot(gm+s*Nmode*m/2,gm+s*Nmode*m/2)+s*HD2+s*s/2*wx(m,m)+s**3/6*trip
  poly=vecdot(G,G)+h*C1+h*h*C2+h**3*C3+h**4*C4+h**5*C5+h**6*C6
  assert np.max(abs(eq-poly))<2e-7,np.max(abs(eq-poly))
  return out,float(np.max(abs(eq-poly)))
 return out
def main():
 rs=np.sin(np.arange(123*4).reshape(4,123)*.231);fixture=realvec(rs)/np.sqrt(Q+.7)[None];_,err=coeffs(fixture,True)
 rows=[]
 for root in (9431,9432):
  Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(12));sumw=0.;S0=np.zeros(5);S2=np.zeros(5)
  for st in range(0,len(Z),32):
   x=realvec(Z[st:st+32])/np.sqrt(Q+.7)[None];Y=field(x);w=np.exp(.7*np.sum(abs(x)**2,axis=1)/2-np.mean(Y**4,axis=(1,2,3))/24);co=coeffs(x)
   S0+=w@co;S2+=w@(co*co);sumw+=sum(w)
  a=S0/sumw;kl=sum(a*h**np.arange(3,8));rows.append(dict(root=root,coeff_expect_display=a.tolist(),coeff_SD_display=np.sqrt(np.maximum(0,S2/sumw-a*a)).tolist(),KL_display=float(kl),Pinsker_rejection_bound_display=float(np.sqrt(max(0,kl)/2))))
 out=dict(scope='actual original passive proposal entropy analytic coefficient formula, static mathematical cubature only; no rigorous population finite-h rejection endpoint',conditional_polynomial_error=err,triples=trip,rows=rows)
 (HERE/'MH_PASSIVE_PROPOSAL_ENTROPY.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
