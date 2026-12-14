from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research291/gate.py').read_text().split('exec(code)')[0])
src2=code[:code.index('  out.append')]+"""
  t=-z*l/d
  W=w*A
  two=(t.T@(W[:,None]*t)).real+np.diag((W@(1/d-1)).real)
  m=W.real.sum()
  v=(W@(2*(1-z[:,0])/(2-z[:,0]))).real-m*m
  v1=J@J
  v2=(two*two).sum()/2
  out.append([m,v,v1,v2,v-v1-v2])
 return np.array(out)
"""
exec(src2)
data=np.vstack([solve(x,192) for x in np.split(X,32)])
print(abs(data[:4]-solve(X[:4],384)).max(0))
assert data[:,4].min()>0
np.save(root/'research293/data.npy',data)
print(data.mean(0))
print(np.quantile(np.sqrt(data[:,4]),[0,.1,.5,.9,1]))
print(np.quantile(data[:,4]/data[:,1],[0,.1,.5,.9,1]))
