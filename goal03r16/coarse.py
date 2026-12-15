"""03R.16 upper moments of Gaussian residual R in the inverse Q metric."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'goal03r14'))
from proof import data, q, shell, F, e0, e1, b, r, up, ceil, prod, comb, factorial, np
from proof import p3,p4,xyz
indices=[np.c_[np.arange(123),122-np.arange(123)],p3,p4]
from functools import lru_cache
from collections import defaultdict

def pack(a):
 return a @ np.array([961,31,1])
def conv(left,right):
 out=defaultdict(int)
 for p,v in left.items():
  for i,x in v:
   for j,y in right.get(-p,()):
    out[i+j]+=x*y
 return out

@lru_cache(None)
def kernel(t):
 n=len(t)-1
 K=[shell[i] for i in t]
 Q=[q[i] for i in t]
 Y=[e1]*2 if n==1 else [F(sum(K)-2*i,100)-b/2 for i in K] if n==2 else [-F(1,6)]*4
 a=sum(x*y for x,y in zip(Q,Y))
 S=sum(Q)**2-sum(x*x for x in Q)
 D=sum(x*(1+F(2,5)*k) for x,k in zip(Q,K))
 return -n*a/(2*(D+S))

def get():
 price=[up(e0*e0/r)]+[F()]*5
 corr=[F()]*6
 mat=[F()]*3
 scale=2**54
 left={};right={};peak=defaultdict(int)
 for u,(terms,ix,grp) in enumerate(data):
  n=u+1
  raw=[]
  for seq,t,m,p in terms:
   f=kernel(t)
   X=F(1)+F(2,5)*shell[seq[0]]
   raw.append(ceil(scale*factorial(n)*(2*X*f/n)**2/prod(q[i] for i in seq)))
   mat[u]+=factorial(u)*m*f*f/p
  assert sum(x*t[2] for x,t in zip(raw,terms))<2**63
  vals=np.array(raw,np.int64)[ix]
  price[n]=up(F(int(vals.sum()),scale))
  for a in range(1,n+1):
   P=xyz[indices[u][:,1:a+1]].sum(1)
   keys,inv=np.unique(pack(P),return_inverse=True)
   y=np.zeros(len(keys),np.int64)
   np.add.at(y,inv.ravel(),vals)
   for key,Y in zip(keys,y):
    peak[n,a,int(key)]+=up(F(int(Y),scale))
  for s,g in enumerate(grp):
   T=[[],[]]
   for seq,t,m,p in terms:
    # i,p,L,A. p is internal, L denotes the s Wick pairings.
    x=kernel(t)**2/(p*q[seq[0]])
    ave=(q[seq[0]]+sum(q[i] for i in seq[2+s:]))/(1+u-s)
    T[0].append(ceil(x*scale))
    T[1].append(ceil(x*ave**2*scale))
   for vals,tab in zip(T,[left,right]):
    assert min(vals)>=0 and sum(x*t[2] for x,t in zip(vals,terms))<2**63
    P=xyz[indices[u][:,1:s+2]].sum(1)
    assert abs(P).max()<=6
    for h in range(u-s+1+int(tab is right)):
     # partial or whole subset among external legs.
     J=xyz[indices[u][:,s+2:s+2+h]].sum(1) if h<=u-s else -P
     assert abs(J).max()<=6
     key=pack(P)*31**3+pack(J)+(31**3//2)
     keys,inv=np.unique(key,return_inverse=True)
     y=np.zeros(len(keys),np.int64)
     np.add.at(y,inv.ravel(),np.array(vals,np.int64)[ix])
     d=defaultdict(list)
     for key,Y in zip(keys,y):
      p,j=divmod(int(key),31**3)
      d[p].append((j-31**3//2,int(Y)))
     tab[u,s,h]=d
 for (u,s,h),H in left.items():
  if h:continue
  for v in range(s,3):
   n=u+v+1-2*s
   dot=conv(left[u,s,0],right[v,s,0])[0]
   for a in range(1,n+1):
    L=u-s;B=v+1-s
    amount=defaultdict(int)
    for i in range(max(0,a-B),min(a,L)+1):
     j=a-i
     weight=comb(L,i)*comb(B,j)
     for key,Y in conv(left[u,s,i],right[v,s,j]).items():amount[key]+=weight*Y
    assert sum(amount.values())==dot*comb(n,a)
    for key,Y in amount.items():
     peak[n,a,key]+=factorial(s)*comb(u,s)*comb(v,s)*up(F(factorial(n)*Y,scale**2*comb(n,a)))
   corr[n]+=factorial(s)*comb(u,s)*comb(v,s)*up(F(factorial(n)*dot,scale**2))
 def show(name,x):print(name,*(float(z) for z in x))
 show('N',list(map(up,mat)))
 show('R1',price)
 show('δ(N²)',corr)
 R=[a+c for a,c in zip(price,corr)]
 show('R',R)
 bound=[F()]*11
 for n in range(6):peak[n,0,0]=R[n]
 tabs=defaultdict(dict)
 for (n,a,key),val in peak.items():tabs[n,a][key]=ceil(val*10**12)**2
 for n in range(6):
  for m in range(6):
   for h in range(min(n,m)+1):
    d=n+m-2*h
    x,y=tabs[n,n-h],tabs[m,m-h]
    num=sum(val*y.get(-key,0) for key,val in x.items())
    contraction=up(F(num,10**48))
    bound[d]+=up(F(comb(n,h)*comb(m,h)*comb(d,n-h)))*contraction
 show('R²',bound)
 return R,list(map(up,mat)),bound

def chaos(C,m):
 # Unnormalised probabilists' Hermites, all coefficients nonnegative.
 x=[up(c*c/factorial(i)) for i,c in enumerate(C)]
 y=[F(1)]
 for _ in range(m):
  z=[F()]*(len(x)+len(y)-1)
  for i,a in enumerate(x):
   for j,b0 in enumerate(y):
    for h in range(min(i,j)+1):
     z[i+j-2*h]+=a*b0*comb(i,h)*comb(j,h)*factorial(h)
  y=z
 return y[0]

if __name__=='__main__':
 R,N,T=get()
 assert chaos([F(0),F(1)],6)>=15
 for m,(cap,ncap) in enumerate(zip(['.006391','.000462','.000832','.010185','.455'],['.012608','.001968','.000970','.000893','.001312']),1):
  upper=chaos(T,m)
  print('R by pairs',2*m,float(upper))
  assert upper<F(cap) and chaos(N,2*m)<F(ncap)
 for x,y in zip(R,['.000823','.002522','.054527','.057197','.010218','.005915']):assert x<F(y)
 for C in [R,N]:
  print('unpaired', 'R' if C is R else 'N')
  for m in range(1,6):
   print(2*m,float(chaos(C,2*m)))
