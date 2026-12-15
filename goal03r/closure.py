"""Stationary closure diagnostic. Reuses research267 arrays after rebuilding if absent."""
import sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research267'))
from run import model
from factor import *
from scipy.sparse.linalg import LinearOperator
def static():
 listpts=list(load(5)[0])
 idx,A,B=load(5)
 x,_,_,_=edge(idx)
 code=np.concatenate([canon(np.array(a,dtype=int)) for a in [[p for p in idx if len(p)==n] for n in range(1,6)]])
 ids=np.array([idx[p] for n in range(1,6) for p in idx if len(p)==n])
 # base 128 permits collisions across degrees, keep separate
 table={n:{} for n in range(7)}
 table[0][0]=0
 for k,j in zip(code,ids):table[len(listpts[j])][k]=j
 table[6]=dict(zip(x,range(len(idx),len(idx)+len(x))))
 assert sum(map(len,table.values()))==len(idx)+len(x)
 f,_,solve,_,r=model()
 base=solve()
 print('active source on passive',max(abs(f(base))),flush=True) # active operator on passive input
 def calc(n):
  op=LinearOperator((n-1,n-1),lambda a:-f(np.r_[0.,a,np.zeros(len(r)-n)])[1:n]/r[1:n])
  rhs=f(np.r_[1.,np.zeros(len(r)-1)])[1:n]/r[1:n]
  y,err=gmres(op,rhs,rtol=3e-13,restart=60,maxiter=5)
  y=np.r_[1.,y,np.zeros(len(r)-n)]
  print('closure',n,err,max(abs(f(y)[1:n])),y[1],flush=True)
  assert err==0
  return y
 return table,np.array([base,calc(len(idx)),calc(len(r))])
def cross(pts,other,table,Y,dual=None):
 # Wick monomial product with pair other
 M=np.zeros((len(pts),len(Y)))
 for n in range(1,5):
  rows=np.array([i for i,p in enumerate(pts) if len(p)==n])
  if not len(rows):continue
  a=np.array([pts[i] for i in rows],int)
  for l in range(3):
   for s in it.combinations(range(2),l):
    for t in it.permutations(range(n),l):
     ok=np.ones(len(a),bool)
     for j,k in zip(s,t):ok&=a[:,k]==122-other[j]
     if not ok.any():continue
     u=a[ok][:,[i for i in range(n) if i not in t]]
     v=np.broadcast_to([other[j] for j in range(2) if j not in s],(len(u),2-l)).astype(int)
     w0=np.column_stack([u,v])
     j=[table[n+2-2*l][k] for k in canon(w0)]
     f=math.prod(q[other[k]] for k in s)
     if dual is not None:np.add.at(dual[0],j,dual[1][rows[ok]]/f)
     else:M[rows[ok]]+=Y[:,j].T/f
 return M
if __name__=='__main__':
 table,Y=static()
def dynamic(N):
 # total momentum 2b. direct unfactored pair replacement at fixed ordered remainder.
 target=(2,2,0)
 pts=[p for n in range(1,N+1) for p,_ in tuples(n,target)]
 index={p:i for i,p in enumerate(pts)}
 I=[];J=[];V=[];W=[];drive=sum(rad/q)
 from array import array
 I=array('i');J=array('i');V=array('d');W=array('d')
 def ins(p,v=0.,w0=0.):
  I.append(i);J.append(index[tuple(sorted(p))]);V.append(v);W.append(w0)
 import mom
 old=mom.orb
 mom.orb=lambda t:tuple(sorted(t))
 for i,p in enumerate(pts):
  if len(p)<N:
   for z,(a,b) in mom.row(p,N).items():ins(z,a,b)
   continue
  ins(p,-sum(q[j] for j in p))
  for j,k in enumerate(p):
   if k==zero:ins(p[:j]+p[j+1:],0.,drive)
  for l in range(2,min(len(p),4)+1):
   for s in it.combinations(range(len(p)),l):
    b=[p[j] for j in s];rem=tuple(k for j,k in enumerate(p) if j not in s)
    h=tuple(sum(P[k][j] for k in b) for j in range(3))
    coef=-sum(q[k] for k in b)/math.prod(q[k] for k in b)
    if l==2:
     if h in H:ins(rem+(H[h],),0.,-2*sum(w(P[k],h)/q[k] for k in b))
     for z,mul in tuples(2,h):ins(rem+z,coef*.5*mul)
    if l==3 and h in H:
     ins(rem+(H[h],),coef)
     if H[h]==zero:ins(rem,0.,sum((sum(rad[k] for k in b)-2*rad[j])*q[j] for j in b)/math.prod(q[k] for k in b))
    if l==4 and h==(0,0,0):ins(rem,coef)
 # independent top row checks for all types of contractions
 arr=np.frombuffer(I,dtype=np.int32)
 for k in np.linspace(0,len(pts)-1,25,dtype=int):
  if len(pts[k])!=N:continue
  row0=mom.row(pts[k],N)
  for j0 in range(np.searchsorted(arr,k+1)-1,-1,-1):
   if I[j0]>k:continue
   if I[j0]<k:break
   a0=row0[pts[J[j0]]];a0[0]-=V[j0];a0[1]-=W[j0]
  assert max(abs(y) for x0 in row0.values() for y in x0)<1e-10
 mom.orb=old
 print('dynamic',N,len(pts),len(I),flush=True)
 return pts,index,*[sparse.csr_matrix((vec,(I,J)),shape=(len(pts),)*2) for vec in (V,W)]
def test(table,Y):
 U=(H[1,0,0],H[1,2,0]);V=(H[1,1,0],)*2
 for N in [2,3,4]:
  pts,idx,A,B=dynamic(N)
  u=idx[U];v=idx[V]
  C=np.hstack([cross(pts,tuple(122-i for i in other),table,Y) for other in [U,V]])
  assert abs(C[u,3:]-C[v,:3]).max()<1e-13
  T=np.empty((5,3))
  for g,cols in [(0,[0]),(.02,[1,2])]:
   D=expm_multiply(A+g*B,C,start=0,stop=.016,num=5)
   T[:,cols]=D[:,u,3+np.array(cols)]-D[:,v,cols]
  print('raw',T)
  for j in (1,2):
   rho=sum(math.exp(-.004*j*sum(q[k] for k in pair)) for pair in (U,V))
   print('h, passive, 5, 6, difference 6-5',j*.004,T[2*j]-rho*T[j],(T[2*j]-rho*T[j])@np.array([0,-1,1]),flush=True)
if __name__=='__main__':test(table,Y)
