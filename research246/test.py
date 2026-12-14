from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research245/run.py').read_text().split("if __name__=='__main__':")[0])
out=root/'research246'
def shift(st,t,y):
 k=np.r_[0,t.cumsum()]
 u=st.copy()
 for i,j in enumerate([0,1,2]):
  D=1-d*(10+9*j*j)
  A=2*d/(1-D*D)*D**abs(k[:,None]-k[FR][None,:])
  L=A@np.linalg.inv(A[FR]+anchor['var'][i]*np.eye(5))
  w=L@(y[::-1,i]-y[:,i])
  u[:,1,j,0]+=w
  u[:,-1,-j,0]+=w.conj()
 return u
print(ix,FR,anchor['var'])
for k,(X,Z,U,film,S) in enumerate(paths):
 st,p,flags=get(X,Z,U)
 for i in range(4):
  idx=4*k+i
  t=flags[:,i]
  y=anchor['y'][idx]
  x=st[:,i]
  z=shift(x,t,y)
  assert abs(shift(z,t,y[::-1])-x).max()<1e-12
  assert abs(shift(x[::-1],t[::-1],y[::-1])-z[::-1]).max()<1e-12
  e=p[:,i]+d*(mix_front(x[:-1])[0]-mix_front(z[:-1])[0])
  mat=make(z,e,t)
  for width in (1,112):
   ref=np.loadtxt(here/f'film{idx}.txt' if width==1 else here/f'full{idx}.txt')[0,3:]
   shifted=np.array(dyn(mat,t,width)[3:])
   C=lambda a,b:-(abs(a[(FR[:,None],*ix)]-b)**2/anchor['var']).sum()
   a=ref+C(x,y)
   b=shifted[[2,3,0,1]]+C(z,y[::-1])
   np.savetxt(out/f'pair{idx}_{width}.txt',[a,b])
   print(idx,width,logsumexp(b)-logsumexp(a),flush=True)

