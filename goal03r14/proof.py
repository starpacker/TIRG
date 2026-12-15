"""Rational and upward integer certificate for a matrix comparison."""
from screen import *
from projection import xyz,p3,p4,k as bare
from math import prod,comb
from powers import up
scale=2**35
q=[i+r for i in shell]
ids=np.searchsorted(k,bare)
assert len(ids)==123 and np.array_equal(k[ids],bare)
def prepare(t):
 u=t.shape[1]-2
 Z=ids[t]
 key=(Z@9**np.arange(u+2,dtype=np.int64))
 uniq,ix,n=np.unique(key,return_inverse=True,return_counts=True)
 terms=[]
 for key0,m in zip(uniq,n):
  seq=tuple(int(key0//9**j%9) for j in range(u+2))
  terms.append((seq,tuple(sorted(seq)),int(m),prod(q[j] for j in seq[2:])))
 grp=[]
 for s in range(u+1):
  P=xyz[t[:,1:s+2]].sum(1)
  assert abs(P).max()<=6
  grp.append(Z[:,0]*13**3+(P+6)@np.array([169,13,1]))
 assert np.all(xyz[t].sum(1)==0)
 return terms,ix.ravel(),grp
data=[prepare(t) for t in (np.c_[np.arange(123),122-np.arange(123)],p3,p4)]
def ceil(x):return -((-x.numerator)//x.denominator)
def certify(w,l,d,verbose=False,linear=F()):
 assert type(l)==type(d)==F and all(type(x)==F for x in w)
 M=[1-h*d-w[0]/l]+[1+i*(c-h/d)-x/l for i,x in zip(shell[1:],w[1:])]
 assert min(M)>0
 D=[m*t for m,t in zip(M,q)]
 base=b*linear+sum(x*size[i]/(i+r) for i,x in zip(shell,w))+w[0]*b*b
 val=F()
 price=[(e0+(2*w[0]*b+linear)/l)**2/(4*M[0])]
 hist=[]
 for u,(terms,ix,grp) in enumerate(data):
  n=u+1
  amp=[]
  raw=F()
  cache={}
  for seq,t,m,p in terms:
   if t not in cache:
    K=[shell[i] for i in t]
    Q=[q[i] for i in t]
    if u==0:
     assert t[0]==t[1]
     Y=[e1+2*w[t[0]]/l]*2
    if u==1:Y=[F(sum(K)-2*i,100)-b/2 for i in K]
    if u==2:Y=[-F(1,6)]*4
    a=sum(x*y for x,y in zip(Q,Y))
    den=sum(D[i] for i in t)
    S=sum(Q)**2-sum(x*x for x in Q)
    f=-n*a/(2*(den+S))
    J=F(factorial(n),4*(n+1))*(a+2*S*f/n)**2/(prod(Q)*den)
    cache[t]=f*f,J
   f2,J=cache[t]
   amp.append(ceil(scale*f2/p))
   raw+=m*J
  price.append(raw)
  z=sum(a*t[2] for a,t in zip(amp,terms))
  assert 0<=z<3*10**9 and min(amp)>=0
  val+=F(factorial(u)*z,scale)
  vals=np.array(amp,np.int64)[ix]
  for s,g in enumerate(grp):
   H=np.zeros(9*13**3,np.int64)
   np.add.at(H,g,vals)
   assert int(H.sum())==z
   hist.append((u,s,H.reshape(9,-1)))
 # Product matrix B=N N^T. One entry per pair of shells.
 tail=[[[F() for i in shell] for j in shell] for m in range(5)]
 for u,s,G in hist:
  for v,t,H in hist:
   if s!=t:continue
   m=u+v-2*s
   dots=G@H[:,::-1].copy().T
   assert dots.min()>=0
   for i,row in enumerate(dots):
    for j,x in enumerate(row):
     tail[m][i][j]+=comb(u,s)*comb(v,s)*factorial(s)*up(F(factorial(m)*int(x),scale**2))
 correction=[F()]
 for m,W in enumerate(tail):
  v=sum(q[i]*q[j]*y*y/(D[i]+D[j]+m*min(D)) for i,row in enumerate(W) for j,y in enumerate(row))
  correction.append(F((m+1)*(m+2),4)*v)
 price+=[F()]*2
 charge=sum((up(a)+up(g))**2 for a,g in zip(price,correction))
 ans=base+l*(E+val+charge)
 if verbose:
  print('M',list(map(float,M)))
  print('projected norms',*[float(up(x)) for x in price])
  print('quadratic corrections',*[float(up(x)) for x in correction])
  print('base, tail, diffusion, force',*[float(t) for t in [base,l*E,l*val,l*charge]])
 print('upper',float(ans),'l,d',float(l),float(d),flush=True)
 return ans
def unit(i):return [F(int(j==i),size[j]) for j in shell]
def run():
 print('shell terms',[len(x[0]) for x in data])
 R=certify([F(1)]*9,F('7.6'),F('1.2'),True)
 P=certify(unit(18),F('.082'),F('2.8'),True)
 U=certify(unit(0),F('7.4'),F('1'),True)
 V=73+R/2+F('1.631')/48
 S=F('2.88')/P-F('.72')*V
 print('4p72 lower',float(4/V),'direct normalized lower',float(S))
 assert R<F('4.313') and P<F('.051257') and U<F('1.356') and S>F('2.05') and 4/V>F('.053198')
if __name__=='__main__':run()
