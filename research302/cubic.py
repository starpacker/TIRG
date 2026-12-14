from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research299/first.py').read_text().split('def correction')[0])
code3=code[:code.index('  out.append')]+"""
  t=-z*l/d
  W=w*A
  c=1/d-1
  g=grad(X[j:j+1],Y[j:j+1],0)[0]@B[j]
  H0=hess(X[j],Y[j])
  H1=B[j].T@H0@B[j]
  d2=(t@H1*t).sum(1)+c@np.diag(H1)
  d3=(t@g)*d2/2+((t@H1)*c)@g
  out.append([(W@d3).real,np.linalg.norm(H1@g),np.linalg.norm(H1,2)])
 return np.array(out)
"""
exec(code3)
data=np.vstack([solve(x,192) for x in np.split(X,32)])
np.save(root/'research302/data.npy',data)
print(np.mean(data,0),np.mean(data**2,0)**.5)
print(abs(data[:3]-solve(X[:3],384)).max(0))
