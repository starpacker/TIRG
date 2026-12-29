"""Integer certificate. Python 3.10+, NumPy. OPENBLAS_NUM_THREADS=1 python certify.py"""
from math import gcd, isqrt
from fractions import Fraction as Q
from collections import Counter,defaultdict
from itertools import permutations, product, combinations
from functools import lru_cache
import numpy as np

S=10**24
B=20000
def dot(x,y): return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
def cross(p,q):
 a,b,c=p; d,e,f=q
 return (b*f-c*e,c*d-a*f,a*e-b*d)
def add(p,q): return tuple(a+b for a,b in zip(p,q))
def mul(p,t): return tuple(a*t for a in p)
def ray(p):
 g=gcd(*p)
 return tuple(a//g for a in p)
def cells(V):
 lines=set()
 for p,q in combinations(V,2):
  v=ray(tuple(a-b for a,b in zip(p,q)))
  if v<(0,0,0): v=mul(v,-1)
  a,b,c=v
  if min(a,a+b,a+b+c)<0<max(a,a+b,a+b+c): lines.add(v)
 P=[[(1,0,0),(1,1,0),(1,1,1)]]
 for L in sorted(lines):
  R=[]
  for T in P:
   vals=[dot(L,p) for p in T]
   if min(vals)>=0 or max(vals)<=0: R.append(T);continue
   A=[]; D=[]
   for i,d in enumerate(vals):
    p=T[i]; q=T[i-1]; e=vals[i-1]
    if d*e<0:
     x=ray(add(mul(p,abs(e)),mul(q,abs(d))))
     A.append(x); D.append(x)
    if d>=0:A.append(p)
    if d<=0:D.append(p)
   R.extend([A,D])
  P=R
 return P
@lru_cache(None)
def seg(p,q):
 # Integral vector lies in (center +- error)/2S. Euler series for atan.
 v=cross(p,q); c=dot(v,v); d=dot(p,q); h=c+d*d
 assert d>0 and c<=2*d*d
 x=S*d//h; u=0; k=0
 while x:
  u+=x;k+=1
  x=(x*c*(2*k))//(h*(2*k+1))
 return mul(v,u),mul(tuple(map(abs,v)),3*(k+1))
def layers(V):
 P=cells(V); masses=defaultdict(int)
 for T in P:
  mid=(0,0,0); err=(0,0,0)
  for i,p in enumerate(T):
   v,w=seg(T[i-1],p);mid=add(mid,v);err=add(err,w)
  n=tuple(map(sum,zip(*T)))
  order=sorted(range(len(V)),key=lambda i:dot(V[i],n))
  active=0
  for i,k in zip(order,order[1:]):
   active|=1<<i
   d=tuple(a-b for a,b in zip(V[k],V[i]))
   assert dot(n,d)>0
   vol=dot(d,mid)+dot(tuple(map(abs,d)),err)
   assert vol>0
   masses[active]+=vol
 return masses,len(P)
def orbit(j,k):
 G=defaultdict(list)
 for p in permutations(range(3)):
  for s in product((-1,1),repeat=3):
   def rot(x):return tuple(x[i]*t for i,t in zip(p,s))
   a,b=rot(j),rot(k);G[add(a,b)].append((a,b))
 return list(G),list(G.values())
def bound(M):
 # Upper bound on trace norm of symmetric integer matrix times B^3.
 # Floating eigensystem only proposes an integer rank-one decomposition.
 e,V=np.linalg.eigh(M)
 V=np.rint(V*B).astype(np.int64);e=np.rint(e*B).astype(np.int64)
 assert (abs(V)<=B).all() and (abs(e)<=192*B).all() and len(M)<=24
 E=M*B**3-(V*e)@V.T
 # Python arbitrary-size sum, all intermediate matrix entries < 4e16
 return sum(map(int,(V*V).sum(axis=0)*abs(e)))+sum(map(int,abs(E).ravel()))
def virial():
 n=64
 integ=Q(4*314159,3*10**5*n**3)*sum(((i+1)**3-i**3)*Q(45*i*i,45*i*i+13*n*n) for i in range(n))
 assert integ>Q(26404,10000) and 81+24*Q(22,7)-18*integ <109

def fourth(O):
 N=Counter(add(x,y) for x in O for y in O);N[(0,0,0)]=0
 H=[x for x in O if x>(0,0,0)]
 A=[[Q(N[add(x,y)]+N[add(x,mul(y,-1))],2) for y in H] for x in H]
 def cost(t):
  w=max(row[i]-t+sum(max(0,v-t) for k,v in enumerate(row) if k!=i) for i,row in enumerate(A))
  return 1+t+max(w,w/len(H))
 return min(map(cost,set(sum(A,[]))))

def compute(j,k,paired):
 O,M=orbit(j,k); m=len(O);h=len(M[0]);assert h*m==48 and m<=24
 Kup=fourth(O)
 V=set(O)
 for row in M:
  for pair in row:
   for v in pair:
    V.add(v)
    if paired:V.update(add(v,l) for l in O)
 V=sorted(V); ind={x:i for i,x in enumerate(V)}
 ix=np.array(list(map(ind.get,O)))
 J,L=np.array([[[ind[x],ind[y]] for x,y in row] for row in M]).transpose(2,0,1)
 if paired:
  E,F=np.array([[[[ind[add(x,l)],ind[add(y,l)]] for l in O] for x,y in row] for row in M]).transpose(3,0,1,2)
 masses,count=layers(V)
 pairs=list(masses); size=(len(V)+7)//8; cache={}
 total=0;trace=0
 for i in range(0,len(pairs),200):
  sub=pairs[i:i+200]
  A=np.unpackbits(np.frombuffer(b''.join(z.to_bytes(size,'little') for z in sub),dtype='u1'),bitorder='little').reshape(len(sub),-1).astype('i1')
  active=A[:,ix]
  D=(A[:,J]-A[:,L]).sum(axis=2)[:,:,None]
  if paired:
   R=(D+(A[:,F]-A[:,E]).sum(axis=2))*active[:,None,:]*active[:,:,None]
   W=R+R.transpose(0,2,1)
  for z,t,v in zip(sub,range(len(sub)),active):
   if paired:
    mat=W[t]; assert abs(mat).max()<=4*h
    key=mat.astype('i1').tobytes()
    if key not in cache: cache[key]=bound(mat)
    value=cache[key];tr=int(np.trace(mat))
   else:
    r=D[t,:,0]*v; u=int(v.sum())*int(r@r)
    value=isqrt(u*B**6*16)+(u!=0); tr=4*int(r.sum())
   total+=value*masses[z]; trace+=tr*masses[z]
 # F is integral nuclear norm divided by (pi*m); use lower pi>3.14159
 ceil=lambda x,y:(x+y-1)//y
 Fup=ceil(total*48*10**5*10**5,2*S*m*4*h*B**3*314159)
 Z=900000+isqrt(int(10**10*109*Kup))+1
 delta=ceil(10**5*Z,48*10**5+Z)
 gap=isqrt(dot(j,j)*10**10)-isqrt(dot(k,k)*10**10)-1
 margin=gap-ceil(delta*(gap+Fup),200000)
 print(j,k,paired,m,Kup,count,len(masses),len(cache),'trace=',round(trace*48/(2*S*m*4*h*3.14159265),6),'Fup=',Fup,'delta=',delta,'gap=',gap,'margin=',margin,flush=True)
 return margin
if __name__=='__main__':
 a=(1,0,0); b=(1,1,0); c=(1,2,0); d=(2,2,0)
 virial()
 for j,k in combinations([d,c,b,a],2):
  for s in [-1,1]:
   paired=(s==-1 and (j,k) in [(d,c),(d,b),(c,b)])
   margin=compute(j,mul(k,s),paired)
   assert margin>0
