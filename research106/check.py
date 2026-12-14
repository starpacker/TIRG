from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
def one(i,k):
 s,R,L,M,V=np.loadtxt(here/f'film{i}_{k}.txt').T
 raw=np.logaddexp(L[0],-L[0])-np.log(2)-M[0]
 inc=R[1:3]+V[1:3]-R[0]
 # use cap on U only, no V in the accept/reject probability
 out=R[3:]-R[0]
 stay=-np.expm1(np.minimum(0,np.log(2)+out))
 a=(np.exp(np.minimum(np.log(2),R[1:3]-R[0])+V[1:3])+stay*np.exp(s[3:]*L[0]-M[0])).mean()
 print(i,k,'incoming',inc,'stay',stay)
 return raw,np.log(a)
def calc(i):
 p,a=one(i,0)
 q,b=one(i,1)
 return [a,b,(np.exp(a)-np.exp(b))*(a-b)/(np.exp(p)+np.exp(q))]
v=np.array([calc(i) for i in range(8)])
print(v)
print('mean',v.mean(0))
