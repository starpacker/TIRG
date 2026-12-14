import numpy as np
from itertools import product
K=[p for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9]
E=[p for p in K if not p[0]%2]
O=[p for p in K if p[0]%2]
A=[(s,s*j,0) for j in range(3) for s in (1,-1)]
q=lambda p:1+9*sum(x*x for x in p)
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
f=np.zeros((6,len(O),len(E)))
for i,a in enumerate(A):
 for j,p in enumerate(O):
  b=sub(a,p)
  if b in E:f[i,j,E.index(b)]=-18*np.dot(p,b)/np.sqrt(q(p)*q(b))
v=np.repeat([.000747,.000438,.000223],2)
Q=np.array(list(map(q,A)))
z=np.einsum('ijk,ijk->i',f,f)
print('mean',z)
D=np.sqrt(Q/v)
print('angle',np.cosh(.5*np.log(np.max(v*Q)/min(v*Q))))
B=np.einsum('ijk,lmk->iljm',f,f)
sig=2*np.sum(B**2,axis=(2,3))
M=z*z@D**2
print('lead',M,'var',D@sig@D)
print('margin',np.sum((2*np.repeat([38,42,32],2)*.995+np.repeat([122,83,29],2))**2/(1/Q+v/5)/v))
o=np.array([1/q(x) for x in O]);e=np.array([1/q(x) for x in E])
print('sizes',o.sum(),e.sum(),o@o,e@e)
J=f[:,[O.index(a) for a in A],:]*np.sqrt(Q)[None,:,None]
print('J',np.sum(J**2,axis=(1,2)))
R=np.einsum('ijk,ijl->kl',J,J)
Rw=np.einsum('ijk,ijl,i->kl',J,J,1/v)
print('R',R.max(),Rw.max(),np.sum(z),np.sum(z/v))
print('slope cost',(np.sqrt(R.max()*np.sum(z/v))+np.sqrt(Rw.max()*np.sum(z)))**2)
print('N', np.sum((z*z+sig.sum(1))/v)*6*o.sum()*(e@e))
hit=np.zeros(len(O))
for a in A:
 for i,u in enumerate(O):
  for b in E:
   c=sub(sub(b,a),u)
   if c in E:hit[i]+=1/q(c)/q(b)
print('hit',hit@o,hit.max(),max(hit*o),np.sum((hit*o)**2))
print('H bound',1.013*(M+D@sig@D)/20*(6*o.sum()+e.sum()))
for wgt in [np.ones(6),1/v]:
 print('bare',wgt@(z*z+sig.sum(1)), 'sumA',np.sum(z*wgt))
# quadratic P entries tr variance and largest op
for weight in [np.ones(6),np.sqrt(1/v),D]:
 c=weight@sig@weight
 print(c,'mean',np.sum(z*z*weight**2))
w=1/v
C0=sum(z*z)+sig.sum()
C1=w@(sig+np.diag(z*z))@w
print(C0,C1,(C0*C1)**.5)
T=(C0*C1)**.5
print('mix',1.013*(M+D@sig@D)+.5*T*(e.sum()+6*(o.sum()+.4))+(np.sqrt(1106715384)+np.sqrt(T*(hit@o+4*max(hit*o))))**2)
