"""Crude but rigorous order-one implicit state/tangent error price at stationary start."""
from burn_bound import F,K,root,C,sigma,ga,passm,moment,U,ceil,fac,comb
from collections import defaultdict
from pathlib import Path
import json
N=len(K);Kmax=max(K)
M=moment(K,F('2.974'),F('.824'),72)
def mp(p):return root((1+sigma*sigma)*M[p],2*p)
def add(*v):
 out=defaultdict(F)
 for x in v:
  for k,z in x.items():out[k]+=z
 return out
def mul(x,y):
 out=defaultdict(F)
 for i,a in x.items():
  for j,b in y.items():out[i+j]+=a*b
 return out
def scale(x,t):return {k:z*t for k,z in x.items()}
def norm(x,p):return sum(z*mp(p*k)**k if k else z for k,z in x.items())
X={1:F(1)};one={0:F(1)}
B={1:F(1+Kmax),2:C/2,3:F(N,6)}
J={0:F(1+Kmax),1:C,2:F(N,2)}
H={0:C,1:F(N)}
LB=add(mul(J,B),{1:F(N),0:F(1,25)*sum(K)})
# replace Z factors by X power in joint Hölder bound, not a pointwise comparison
LF=add(mul(mul(H,B),X),B,mul(J,add(mul(J,X),X)),scale(X,N))
JF=add(mul(H,X),one)
def price(p,Jnorm,Lnorm,extra=F()):
 Cm=root(F(2*(p-1),3),2)*Jnorm;Cd=Lnorm/2+extra
 Cp=F(p*(p-1))*F(2)**(p-4) if p>=3 else F(1)
 K0=max(2*Cd,Cm,2*root(Cp/F(p),2)*Cm)
 return K0,Cm,Cd
S={}
for p in [2,3,4,6,9,12]:
 K0,Cm,Cd=price(p,root(F(N),2)*norm(J,p),norm(LB,p))
 S[p]=K0
T={}
for p in[2,3,4]:
 z=mp(3*p);extra=S[3*p]*((N*(z+F(1,2))+C)*z+1)
 K0,Cm,Cd=price(p,root(F(N),2)*norm(JF,p),norm(LF,p),extra)
 T[p]=dict(K=float(K0),h_max_from_state=float(1/S[3*p]),state_force_constant=float(extra))
out=dict(scope='stationary-start implicit backward Euler sufficient strong Lp state and mass-tangent order-one bounds, coarse polynomial constants; NOT a useful timestep or simulated run',state={str(p):float(z)for p,z in S.items()},tangent=T,warning='bound assumes exact implicit resolvent and same stationary X,Z at initial time; finite-burn and solver residual fees still needed')
print(json.dumps(out,indent=2));Path('implicit_bound.json').write_text(json.dumps(out,indent=2)+'\n')
