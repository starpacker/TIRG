from pathlib import Path
root=Path(__file__).resolve().parents[1]
controlcode=(root/'research331/control.py').read_text().replace('research331/data.npy','research335/data.npy')
exec(controlcode.split('def compute')[0])
def transported(z,k,j,mv,rev):
 x,y=(np.where(mv,j,k),np.where(mv,k,j)) if rev else (k,j)
 order=range(N-1,-1,-1) if rev else range(N)
 start=x[order[0]]
 p=z[x]
 f,F,H=mix_front(p)
 e=z[y]-p-d*f
 Z=z.copy()
 for t in order:Z[y[t]]=Z[y[t]]*obs+(R*Z[x[t]]+e[t])*hidden
 l,W,g=model(Z,k,j,mv,rev)
 w=np.zeros_like(z)
 w[start]=W[start]
 for t in order:
  u=w[x[t]:x[t]+1]
  wx=u-d*(Q*u+fft(ifft(p[t:t+1])**2*ifft(u)/2))
  w[y[t]]=(wx[0]+W[y[t]]-R*W[x[t]])*hidden
 def deriv(z0,k0,j0,mv0):
  def eval1(w0):
   delta=w0[y]-w0[x]+d*(Q*w0[x]+fft(ifft(p)**2*ifft(w0[x])/2))
   assert abs(delta*hidden-W[y]+R*W[x]).max()<1e-10
   c,b,r=gate_deriv(z0,k0,j0,mv0)(w0)
   ref=dot(z0[:1]/S,w0[:1])[0]+dot(z0[j0]-R*z0[k0],w0[j0]-R*w0[k0]).sum()/.002
   target=dot(Z[start:start+1]/S,W[start:start+1])[0]+dot(Z[y]-R*Z[x],W[y]-R*W[x]).sum()/.002
   return c-ref+target,b,r
  return eval1
 return l,w,deriv
controlcode=controlcode[controlcode.index('def compute'):].replace('l,w,g=model(z,k,j,mv,rev)','l,w,fn=transported(z,k,j,mv,rev)').replace('gate_deriv(z,k,j,mv)(w)','fn(z,k,j,mv)(w)')
exec(controlcode)
