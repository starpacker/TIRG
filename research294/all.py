from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research291/gate.py').read_text().split('exec(code)')[0])
vec=np.r_[np.zeros((1,3),int),p,-p]
vec=(vec+6)%13-6
idx={tuple(x):i for i,x in enumerate(vec)}
T=np.zeros((123,123),complex)
T[0,0]=1
T[1:62]=(I[1:62]+1j*I[62:])/np.sqrt(2)
T[62:]=T[1:62].conj()
assert np.array_equal(Q,1+9*(vec**2).sum(1))
ii,jj,kk=np.array([(i,j,idx[tuple(-x-y)]) for i,x in enumerate(vec) for j,y in enumerate(vec) if tuple(-x-y) in idx]).T
def coef(i,j,k):return -9*(vec[i]*vec[j]).sum(1)*(h*Q[k]-1)
coeff=.01*s**3*(coef(ii,jj,kk)+coef(jj,kk,ii)+coef(kk,ii,jj))/3
assert abs(np.sqrt(6*coeff@coeff)-.0041884297623952585)<1e-15
pick=(ii<=jj)&(jj<=kk)
mult=np.where(ii==kk,1,np.where((ii==jj)|(jj==kk),3,6))
src2=code[:code.index('  out.append')]+"""
  P=T@B[j]
  m=(-z*l/d)@P.T
  W=w*A
  C=(1/d-1).T@(W[:,None]*m)
  pair=3*((P[ii]*P[jj]*C.T[kk]).sum(1)@coeff)
  u,v,b=ii[pick],jj[pick],kk[pick]
  triple=W@((m[:,u]*m[:,v]*m[:,b])@(mult*coeff)[pick])
  out.append([pair.real,triple.real,(pair+triple).real])
 return np.array(out)
"""
exec(src2)
data=np.vstack([solve(x,192) for x in np.split(X,32)])
print(abs(data[:2]-solve(X[:2],384)).max(0))
np.save(root/'research294/all.npy',data)
print(np.mean(data**2,0)**.5,abs(data).max(0))
