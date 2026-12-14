from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research274'))
from quad import *
src=(here/'quad.py').read_text()
src=src[src.index('def model'):src.index('if __name__')]
src=src.replace('def model(X,g,N):','def approx(X,g,N,level):').replace('Y=X+h*(g*F-G)','Y=X-h*G').replace(' R=red(abs(L)**2)',''' T=h*g*F/s
 Z=h*h*q*q/2
 mu+=red(2*0*abs(T)+(L*T.conj()).real+Z*abs(T)**2).sum(-1)
 L+=2*Z*T
 Y+=s*T
 R=red(abs(L)**2)''').replace('levels==46','levels==level')
exec(src)
def calc(x,level):
 i=np.where(levels==level)[0][0]
 a=red(np.ones_like(q))[i]
 F=ft(np.sum(inv(1j*ks*x[:,None])**2,axis=1))
 G=freq*x+ft(inv(x)**3/6)
 T=.02*h*F/s
 t=red(abs(T)**2).sum(-1)
 def P(k):
  y=x-h*G+s*k*T
  v=red(abs(y)**2)[:,i]/a
  u=v-red(abs(x)**2)[:,i]/a+s*s
  return u*u+(4*s*s*v+2*s**4)/a
 r0=P(0);r1=(P(1)+P(-1))/2;r2=(P(2)+P(-2))/2
 odd=(np.exp(t)*r2-np.exp(-t)*r0)/2
 even=(np.exp(t)*r2+np.exp(-t)*r0)/2-2*r1+r0
 return np.sqrt(odd),np.sqrt(even)
if __name__=='__main__':
 err=np.load(here.parent/'research278/res0.npy')[:,5]
 for lev in [10,19,46]:
  O,E=calc(X,lev)
  a,b,c=[approx(X,g,192,lev)[-1] for g in [0,.02,-.02]]
  dy=(b+c)/2-a
  print(lev,np.median(err*O),np.median(err*E),np.median(dy),np.sum(dy>err*E),np.mean(dy),np.mean(err*E),flush=True)
  np.save(Path(__file__).with_name(str(lev)+'.npy'),np.stack([O,E,a,b,c,err]))
