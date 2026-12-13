from pathlib import Path
root=Path(__file__).resolve().parents[1]
stage=(root/'research047/run.py').read_text()
exec(stage.split('def calc')[0])
import math
from math import factorial,comb
from numpy.polynomial.hermite_e import hermegauss
prior=root/'research037'
# Import earlier symbolic expressions without re-running trajectories
exec((prior/'residual.py').read_text().rsplit('exec(source)',1)[0])
here=Path(__file__).resolve().parent
n=N
ifft=inv
dot=lambda a,b:avg(inv(a)*inv(b))
def mix_front(x):
 return -freq*x-fft(inv(x)**3/6),fft((inv(1j*ks*x[:,None])**2).sum(1)),None
fft=ft
exec(source[source.index('def ft('):source.index('def avg(')])
# Assemble only stage functions, never call archived drivers
exec(source[source.index('def shift('):source.index('def calc(')])
part=source[source.index('def calc('):source.index(' def mass(')]
part=part.replace('hermegauss(7)','hermegauss(4)')+' return rms\n'
exec(part)
other=part.replace('def calc','def second').replace(' m=x+d*V',''' baseline=mix_front(x)[0]
 move=d*(V-baseline)
 m=x+d*baseline''').replace(' A=a[:,None,None,None]',' A=0;offset=0').replace(' B=b[:,None,None,None]',' B=ifft(move); QB=ifft(freq*move)').replace('=B+B**3/6','=QB+B**3/6')
exec(other)
idx=np.arange(-6,7)%rows[0][2].shape[0]
I=np.arange(-6,7)%N
pts=np.cos(np.pi*np.arange(6)/5)
a=.073*(1+pts)
b=a+d*(2.28-2.68*a)
hist=2.28/2.68*(1-.99732**np.arange(64))
weights=np.abs(np.polynomial.chebyshev.chebvander(hist/.073-1,5)@np.linalg.inv(np.polynomial.chebyshev.chebvander(pts,5)))
def error(X,F):
 u=np.max(abs(inv(X)))
 f=np.max(abs(inv(F)))
 q=np.max(abs(inv(freq*X)))
 x=u+4.8
 # bound sup of projected cubic by sqrt(123) times pointwise cube
 drift=q+4.8+11.1*x**3/6+.02*f+16
 y=x+d*drift+2
 def G(z):return 82*z+z**3/6
 bound=(x+y)**4/24+d/4*(G(x)**2+G(y)**2)
 return 8*bound*128.**(-6)/(1-1/128)
raw=[]
for i,j,x in rows:
 X=np.zeros((N,N,7),complex)
 X[I[:,None],I]=x[idx[:,None],idx,:7]
 X*=mask
 F=fft((inv(1j*ks*X)**2).sum(0))
 e=error(X,F)
 sample=np.repeat(X[None],6,axis=0)
 for s in (-1,1):
  M=calc(sample,s*a,s*b,s)
  T=second(sample,s*a,s*b,s)
  raw.append([i,j,s,e,*M,*T])
np.savetxt(here/'raw.csv',raw,delimiter=',')
print('errors',np.quantile(np.array(raw)[:,3],[0,.5,1]))
np.savetxt(here/'weights.csv',weights,delimiter=',')
