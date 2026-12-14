from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research023/independent.py').read_text().split('M=sum(ceil')[0])
D={i:F(sum(ceil(d[j]*pair[sub(i,j)],grid*K[j]) for j in K),2*q*grid) for i,q in K.items()}
for q in sorted(set(K.values())):
 i=next(i for i in K if K[i]==q)
 A=1+F('1.665')/q
 print(q,float(D[i]),*[float(A*A+A-(A+4)**2*D[i]/(t+D[i])) for t in [1,2,3]])
import numpy as np
assert low>333*grid//100 and high<337*grid//100
P=np.array(list(K),dtype=np.int64)
Q=np.array(list(K.values()),dtype=np.int64)
G=9*P@P.T
ok=Q[:,None]+Q[None,:]+2*G<=83
A=G*ok
B=A+4*ok
groups=defaultdict(list)
for i,j in product(range(len(P)),repeat=2):groups[tuple(P[i]+P[j])].append((i,j))
U=np.zeros((3,len(K)),dtype=np.int64)
for n,L in groups.items():
 i,j=np.array(L).T[:,:,None]
 k,l=np.array(groups[tuple(-x for x in n)]).T[:,None,:]
 def val(Z):return Z[i,j]*Z[k,l]+Z[i,k]*Z[j,l]+Z[i,l]*Z[j,k]
 x,y=val(A),val(B)
 den=Q[i]*Q[j]*Q[k]*Q[l]
 for h,z in enumerate([x,y,x-y]):
  N=64*z*z
  assert N.max()<9*10**10
  vals=(N*10**7+den-1)//den
  assert vals.max()<10**13
  np.add.at(U[h],i[:,0],vals.sum(axis=1))
for h in range(3):
 total=F(0)
 for i,(p,q) in enumerate(K.items()):
  a=1+F('1.665')/q
  if h<2:
   r=4*h
   S=sum(F(int(t)*d[j],q*K[j]*grid) for t,j in zip([A,B][h][i]**2,K))
   c=F(2*abs(q-1-r),q)+8*S
  else:
   terms=[F(int(t)*d[j],q*K[j]*grid) for t,j in zip(B[i]**2-A[i]**2,K)]
   c=8*max(sum(max(t,0) for t in terms),-sum(min(t,0) for t in terms))+F(48*abs(q-5)+384,100*q)
  u=F(int(U[h,i]),10**7)
  opts=[]
  for bv in [24,26,28,30]:
   b=F(bv,10)
   for t0 in range(1,41):
    t=F(t0,10)
    alpha=a*(a+1)-(a+1+b)**2*D[p]/(D[p]+t)
    beta=3+6*b-b*b-t
    if alpha>0 and (a*t-(1+b)*D[p])>=0:
     opts.append((c*c/alpha+u/(2*beta),bv,t0))
  best=min(opts)
  total+=best[0]
  if p==next(v for v in K if K[v]==q):print(h,q,float(c),float(u),best[1:])
 print('variance',h,float(total/10**14),sum(map(int,U[h]))/10**7)
