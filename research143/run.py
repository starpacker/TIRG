from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research140/run.py').read_text().split('exec(p137[p137.index(\'source111=')[0])
from numpy.polynomial.legendre import leggauss
def orbitinfo(a,edges):
 states=np.concatenate([a]+[x for t,x in edges if t])
 parity=(-1.)**np.arange(len(states))
 u=np.mean(parity*np.log(np.sqrt(dot(states,states))))
 return states,parity,u
def audit(a,edges):
 X,p,u=orbitinfo(a,edges)
 b,F,H=mix_front(X)
 Q=freq*X
 C=-b-Q
 # Laurent coefficients, t direction x up y down
 h6=d*dot(C,C)/4
 h4=d*dot(Q,C)/2-dot(X,C)/4
 h2=d*dot(Q,Q)/4
 co=np.stack([-h6[1:],-h4[1:],-h2[1:]-dot(X[:-1],C[1:])/2,np.zeros(len(X)-1),h2[:-1]+dot(X[1:],C[:-1])/2,h4[:-1],h6[:-1]],axis=1)
 tx=X[1:]-X[:-1]
 f=tx-d*b[:-1];z=-tx-d*b[1:]
 A=H[:-1]-H[1:]+(dot(f,f)-dot(z,z))/(4*d)
 assert np.max(abs(co.sum(1)-A))<1e-9
 return co,p,u
def shiftall(a,edges,t):
 x=a*np.exp(t)
 out=[]
 for ok,v in edges:
  if ok:t=-t
  out.append((ok,v*np.exp(t) if ok else v))
 return x,out
def evaluate(a,ext,read,idx,flip):
 co,p,u=audit(a,ext)
 np.savetxt(here/f'co{idx}.txt',co)
 np.savetxt(here/f'axis{idx}.txt',[u,int(flip)])
 print(idx,u,np.min(co@np.arange(-6,7,2)),len(co),flush=True)
 np.savez_compressed(here/f'path{idx}.npz',x=a,flags=[t for t,v in ext],items=np.concatenate([v for t,v in ext]),read=read)
if __name__=='__main__':exec(p137[p137.index('source111='):])
