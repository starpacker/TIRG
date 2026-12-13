from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
from math import isqrt
Z=ZipFile(Path(__file__).resolve().parents[1]/'archive/TIRG_D_ITER_013.zip')
def src(name):return Z.read('iter013/'+name+'.py').decode()
K=[k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9]
q={k:1+9*sum(x*x for x in k) for k in K}
def add(i,j):return tuple(x+y for x,y in zip(i,j))
def up(x):return F(-(-x*10**12//1),10**12)
def down(x):return -up(-x)
V={k:F(1) for k in K}
def step(V):
 hi=up(sum(V[k]/q[k] for k in K))
 lo=down(sum(1/(q[k]+hi/2) for k in K))
 conv=defaultdict(F)
 for i,j in product(K,repeat=2):
  conv[add(i,j)]+=V[i]/(q[i]*q[j])
 out={}
 for i in K:
  a=1+lo/(2*q[i])
  r=sum(conv[add(i,j)]/q[j] for j in K)/(6*q[i])
  out[i]=min(V[i],up(1/a+r/a**2))
 print('w',float(lo),float(hi),'d0',float(out[0,0,0]))
 return out
for _ in range(5):V=step(V)
def compute():
 ns={'__name__':'exact','new':[V[k] for k in K]}
 code=src('tensor_bound').replace('V=[1-c/int(x) for x in q]','assert list(map(tuple,K))==list(keys); V=new')
 ns['keys']=K
 exec(code,ns)
 return ns['energy']()
if __name__=='__main__':print([float(x) for x in compute()])
