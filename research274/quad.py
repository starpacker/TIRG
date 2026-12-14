import numpy as np
from pathlib import Path
here=Path(__file__).parent
X=np.load(here.parent/'research051/dev.npy')
src=(here.parent/'research047/run.py').read_text()
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
exec('N=13'+src.split('N=13')[1].split('def calc')[0])
h=.001
s=np.sqrt(2*h)
K=np.indices(freq.shape)
n=mask*((K[2]>0)+1)
q=np.rint(freq)
assert n.sum()==123
levels=np.unique(q[mask])
def red(x):
 return np.stack([(x*n*(q==i)).sum(axis=axes) for i in levels],axis=-1)
def model(X,g,N):
 u=inv(X)
 F=ft(np.sum(inv(1j*ks*X[:,None])**2,axis=1))
 G=freq*X+ft(u**3/6)
 Y=X+h*(g*F-G)
 y=inv(Y);r=y-u
 J=(freq+.123)*Y+ft(y**3/6)
 v=inv(J)
 mu=.2042355+h/4*(avg(v**2-inv(G)**2)+12.99*(avg(y*y)+.246))
 mu-=(avg(r**3*(y+u)+1.476*r*y)+3*.246**2)/24
 L=s*(h/2*((freq+.123)*J+ft(y*y*v/2)+12.99*Y)-ft((3*r*r*(y+u)+r**3+1.476*(r+y))/24))
 R=red(abs(L)**2)
 c=h*h*levels**2/2
 mult=red(np.ones_like(q))
 I=np.where(levels==46)[0][0]
 a=mult[I]
 x=red(abs(X)**2)[:,I]/a
 m=red(abs(Y)**2)[:,I]/a
 dot=red((L*Y.conj()).real)[:,I]/a
 raw=m-x+s*s
 gen=2*h*(1+red((X.conj()*(g*F-G)).real)[:,I]/a)
 t,w=np.polynomial.legendre.leggauss(N)
 t=120*(1+t)
 w=120*w/(np.pi*(.25+t*t))
 z=.5+1j*t[:,None]
 d=1+2*z*c
 M=np.exp(-z.T*(mu[:,None]-c@mult)-.5*(np.log(d)@mult)[None,:]+.5*(R@(z*z/d).T))
 b=(z/d[:,I,None]).T
 val=m[:,None]-x[:,None]-2*s*dot[:,None]*b+s*s*(1/d[:,I]+b*b*R[:,I,None]/a)
 return np.array([x,mu,R.sum(1),gen,raw,M.real@w,(M*val).real@w])
if __name__=='__main__':
 res=[]
 for g in [0,.02,-.02]:
  v=model(X,g,192)
  print(g,np.max(abs(v-model(X,g,384)),axis=-1),flush=True)
  res.append(v)
 np.save(here/'quad.npy',res)
 x,mu,var,gen,raw,acc,d=res[0]
 print(len(x),x.mean(),acc.mean(),acc.std(),gen.std(),d.std())
 def err(y,c):
  pred=c@np.linalg.lstsq(c,y,rcond=None)[0]
  print('res',np.mean(y),y.std(),np.std(y-pred))
 for y in [d, (res[1][-1]-res[2][-1])/2, (res[1][-1]+res[2][-1])/2-d]:
  c=np.stack([np.ones(len(d)),gen,raw],axis=-1)
  err(y,c)
  err(y,np.column_stack([c,mu,var,gen*mu,gen*var]))
  err(y,np.column_stack([c,mu,var,gen*mu,gen*var,gen*acc,raw*acc,acc]))
 oi=(res[1][3]-res[2][3])/2
 oraw=(res[1][4]-res[2][4])/2
 om=(res[1][1]-res[2][1])/2
 ov=(res[1][2]-res[2][2])/2
 oa=(res[1][5]-res[2][5])/2
 od=(res[1][-1]-res[2][-1])/2
 for a in [[oi,oraw],[oi,oraw,oi*mu,oi*var,om,ov,gen*om,gen*ov],[oi,oraw,oi*acc,oraw*acc,gen*oa,raw*oa,oa,om,ov]]:
  err(od,np.stack(a,axis=1))
