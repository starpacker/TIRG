"""Check matrix inequalities exactly for the saved binary64 entries."""
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
folder=Path(__file__).resolve().parent
def exact(x):return np.vectorize(Q,otypes=[object])(x)
d=np.load(folder/'full.npz');f=np.load(folder/'gram.npz');g=np.load(folder/'seven.npz')
G,T,Y,y,B,L=[exact(d[k]) for k in ('G','T','Y','y','B','L')]
X=exact(f['X'][:,:4]);E=exact(np.load(folder/'xy.npy'))
A,H=map(exact,(g['G'],g['T']))
P=exact(f['7'][:4,:4])
def pd(M):
 assert (M==M.T).all()
 while len(M):
  assert M[0,0]>0
  M=M[1:,1:]-M[1:,:1]*M[:1,1:]/M[0,0]
def sym(M):return (M+M.T)/2
G,T,B,A,H,P=map(sym,(G,T,B,A,H,P))
R=G-Y.T@Y
S=T-(X-Y).T@(X-Y)
for a in (G,T,R,S,A,H,B,P):pd(a)
m=np.block([[R+X.T@X,-X.T@X+E+L.T],[-X.T@X+E.T+L,X.T@X+B-E-E.T]])
z=np.zeros_like(G)
def diag(a,b):return np.block([[a,z],[z,b]])
t,u,c=map(Q,('.179','.164','1.23'))
M=(1-t)*m+diag((1-1/t)*S+(1-u)*A+(1-1/u)*(1+c)*H,(1-1/u)*(1+1/c)*P)
h=np.r_[y,np.zeros_like(y)]
pd(M-Q('.952')**2*np.outer(h,h))
print('7+8 corrected norm ratio > .952 (stored Grams)')
for a,b,t,r in [(G,T,'.106','1.444'),(G+A,T+H,'.089','1.65')]:
 t=Q(t);pd((1-t)*a+(1-1/t)*b-Q(r)**2*np.outer(y,y))
 print('uncorrected ratio >',r)
assert Q('1.932')**2 > Q('1.24')**2*(Q('1.539')**2+Q('.199')**2)
assert Q('1.24')*Q('.952')>Q('1.18')
print('paired global Cauchy price > 1.18 conditional on Gram inputs')

# parity split. h is the normalized center functional
t=Q('.206')
pd((1-t)*m+diag((1-1/t)*S,z)-Q('.628')**2*np.outer(h,h))
t=Q('.179')
m8=(1-t)*m+diag((1-1/t)*S,z)
pd(M-Q('.9')*m8-Q('.50')*np.outer(h,h))
# execute the previous rational tests to recover common stationary constants
import runpy
data=runpy.run_path(str(folder.parents[1]/'goal03r2/even.py'))
a,d,g,b,K,s,pimu=[data[i] for i in ('a','d','g','b','K','s','pimu')]
assert 2*g*g*sum((i/(i+a))**2 for i in K.values())<Q('.31')**2
assert d+s<Q('1.68')**2
assert pimu/b>Q('2.25')
assert Q('.628')*Q('1.82')>Q('1.13')
assert Q('.95')*Q('1.2')>Q('1.13')
assert Q('.50')-Q('.1')*Q('1.2')**2>Q('.596')**2
assert Q('2.25')-Q('.31')*Q('1.82')>Q('1.68')
assert Q('.628')*Q('.95')+Q('.596')>Q('1.13')
print('separate even and odd global prices sum > 1.13 conditional on stored Grams')
