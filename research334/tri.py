from pathlib import Path
root=Path(__file__).resolve().parents[1]
controlcode=(root/'research331/control.py').read_text().replace('research331/data.npy','research334/data.npy')
exec(controlcode.split('def compute')[0])
def triangular(z,k,j,mv,rev):
 x,y=(np.where(mv,j,k),np.where(mv,k,j)) if rev else (k,j)
 order=range(N-1,-1,-1) if rev else range(N)
 p=z[x]
 f,F,_=mix_front(p)
 e=z[y]-p-d*f
 a=(j>48 if rev else j<=64)
 l=.01*dot(e[a]*hidden,F[a]).sum()
 w=np.zeros_like(z)
 for t in order:
  v=w[x[t]:x[t]+1]
  wx=v-d*(Q*v+fft(ifft(p[t:t+1])**2*ifft(v)/2))
  w[y[t]]=(wx[0]+(2e-5*F[t] if a[t] else 0))*hidden
 assert abs(w[:,obs]).max()==0
 def deriv(z0,k0,j0,mv0):
  def eval1(w0):
   delta=w0[y]-w0[x]+d*(Q*w0[x]+fft(ifft(p)**2*ifft(w0[x])/2))
   assert abs((delta-2e-5*a[:,None,None,None]*F)*hidden).max()<1e-10
   visible=-dot(delta*obs,e).sum()/.002
   c,b,r=gate_deriv(z0,k0,j0,mv0)(w0)
   ref=dot(z0[:1]/S,w0[:1])[0]+dot(z0[j0]-R*z0[k0],w0[j0]-R*w0[k0]).sum()/.002
   # reverse flag gradients differ, so recompute using its own accepted edge orientation
   X,Y=z0[x],z0[y]
   fm,_,J=mix_front(Y)
   r0=X-Y-d*fm
   da=-dot(f,w0[x])+dot(fm,w0[y])+dot(e,delta)/.002
   da-=dot(r0,w0[x]-w0[y]+d*(Q*w0[y]+fft(ifft(Y)**2*ifft(w0[y])/2)))/.002
   H=mix_front(X)[2]
   A=H-J+(dot(e,e)-dot(r0,r0))/.004
   assert abs(c-ref-(-l+visible+da[mv0&(A<0)].sum())).max()<1e-7
   return visible+da[mv0&(A<0)].sum(),b,r
  return eval1
 return l,w,deriv
controlcode=controlcode[controlcode.index('def compute'):].replace('l,w,g=model(z,k,j,mv,rev)','l,w,fn=triangular(z,k,j,mv,rev)').replace('gate_deriv(z,k,j,mv)(w)','fn(z,k,j,mv)(w)')
exec(controlcode)
