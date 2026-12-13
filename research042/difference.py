from pathlib import Path
source=(Path(__file__).resolve().parents[1]/'research023/independent.py').read_text()
exec(source.split('M=sum(ceil')[0])
B={(i,j):9*sum(x*y for x,y in zip(i,j)) if plus(i,j) in K else 0 for i,j in product(K,repeat=2)}
C={(i,j):B[i,j]+4 if plus(i,j) in K else 0 for i,j in product(K,repeat=2)}
H=0
for i,q in K.items():
 pos=neg=0
 for j in K:
  a=C[i,j]**2-B[i,j]**2
  v=ceil(abs(a)*d[j],q*K[j])
  if a>=0:pos+=v
  else:neg+=v
 # mean0 in [0,.24], difference <=.12
 a=8*max(pos,neg)+ceil(4*grid*(12*abs(q-5)+4*24),100*q)
 H+=a*a
T=0
def quad(D):
 return D[i,j]*D[k,l]+D[i,k]*D[j,l]+D[i,l]*D[j,k]
for i,j in product(K,repeat=2):
 n=tuple(-x-y for x,y in zip(i,j))
 for l in K:
  k=sub(n,l)
  if k not in K:continue
  num=8*(quad(C)-quad(B))
  T+=ceil(grid*num*num,K[i]*K[j]*K[k]*K[l])
v=F(6*H+T*grid,12*grid**2*10**14)
print(H,T,v,float(v),float(v)**.5)
