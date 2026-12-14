from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research103/check.py').read_text().split('def density')[0])
for n in [12,24]:
 rows=[]
 for i in range(8):
  p=here/f'grid{i}_{n}.txt'
  if not p.exists():break
  a=np.loadtxt(p,ndmin=2)
  if len(a)<n+1:break
  t,w,r,h,b=a[1:].T
  s=r+np.log(w)
  z=logsumexp(s+h)-logsumexp(s+b)
  u=f[i]*1e-5
  lo=2*u*np.arctanh(u)+(2*np.arctanh(u)+2*u/(1-u*u))*(np.tanh(z/2)-u)
  W=s+np.logaddexp(h,b)
  W=np.exp(W-logsumexp(W))
  before=W@((h-b)*np.tanh((h-b)/2))
  after=z*np.tanh(z/2)
  assert after<before+1e-14
  rows.append([z,lo,before,after])
 print(n,len(rows))
 if rows:
  print(np.array(rows))
  print('mean',np.mean(rows,axis=0))
