"""Shell-resolved support function; floating proposals, rational verification."""
from orthogonal import *
import numpy as np
from scipy.optimize import minimize
shell=sorted(set(K.values()))
size=Counter(K.values())
J=np.arange(len(shell))
nz=J[1:]
def table():
 terms={}
 rows=[]
 for n,T in enumerate(tables(),2):
  for t,count in T.items():
   if t!=tuple(sorted(t)):continue
   rate=sum(i+r for i in t)
   sym=sum((i+r)*(F(sum(t)-2*i,100)-b/2 if n==2 else -F(1,6)) for i in t)
   mult=factorial(n+1)
   prod=F(1)
   for i,m in Counter(t).items():
    mult//=factorial(m)
    prod*=(i+r)**m
   wt=mult*count*factorial(n)*sym*sym/(prod*(n+1))
   alpha=[(k+r)*t.count(k) for k in shell]
   terms[t]=wt,alpha
   rows.append([float(wt)]+list(map(float,alpha)))
 return terms,np.array(rows)
T,mat=table()
wt=mat[:,0];rates=mat[:,1:]
k=np.array(shell)
N=np.array([size[i] for i in shell])
Q=k+float(r);variance=N/Q
z=variance.copy();z[0]+=float(b*b)
def calc_exact(w,l,d):
 # nonnegative weights per real mode
 M=[l*(1-h*d)-w[0]]+[l*(1+i*(c-h/d))-x for i,x in zip(shell[1:],w[1:])]
 assert min(M)>0
 y=l*E+sum(x*size[i]/(i+r) for x,i in zip(w,shell))+w[0]*b*b
 y+=(l*e0+2*w[0]*b)**2/(4*M[0])
 y+=sum((l*e1+2*x)**2*size[i]/(4*m*(i+r)) for x,m,i in zip(w,M,shell))
 return y+l*l*sum(v/sum(a*m for a,m in zip(row,M)) for v,row in T.values())/4
def cost(w,l,d):
 C=1+k*(float(c)-float(h)/d)
 C[0]=1-float(h)*d
 M=C*l-w
 if min(M)<=0:return 1e5+1e4*abs(min(M))
 return z@w+l*float(E)+(l*float(e0)+2*w[0]*float(b))**2/(4*M[0])+((l*float(e1)+2*w)**2*variance/M).sum()/4+l*l*(wt/(rates@M)).sum()/4
def propose(w):
 x=np.array([float(t) for t in w])
 norm=x.sum();x/=norm
 l=3*max(x[0],max(x[1:]/k[1:]))+.15
 res=minimize(lambda a:cost(x,*a),[l,1.55],method='Nelder-Mead',bounds=[(.00001,100),(.6,3.78)],options=dict(xatol=1e-9))
 return F(round(res.x[0]*norm*10**9),10**9),F(round(res.x[1]*10**8),10**8)
def bound_shell(w,show=False):
 l,d=propose(w)
 y=calc_exact(w,l,d)
 if show:print('weights',list(map(float,w)),'support',float(y),'lambda, d',float(l),float(d))
 assert abs(cost(np.array(list(map(float,w))),float(l),float(d))-float(y))<1e-7
 return y
def run():
 print('sorted kernels',len(T))
 for w in [[F(1)]*9,[F(0)]+[F(1)]*8]:
  assert bound_shell(w,True)<(F("5.045") if w[0] else F("3.283"))
 for i in [0,9,18,27,36,45,54,72]:
  w=[F(int(i==j),size[j]) for j in shell]
  assert bound_shell(w,True)<F({0:"2.036",9:".12234",18:".06269",27:".04630",36:".03724",45:".02534",54:".02132",72:".01746"}[i])
if __name__=='__main__':run()
