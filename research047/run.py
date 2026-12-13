from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
src=(here.parent/'research033/run.py').read_text()
src=src.split('  for s in [0,')[0]+'''
  for i in range(4):rows.append((4*k+i,n,x[i].copy()))
  a=np.where(t,b,a)
  x=np.where(t[:,None,None,None],y,x)
'''
exec(src)
from scipy.fft import dct,rfftn,irfftn,fftfreq,rfftfreq
from parity_reference import n as old
N=13
axes=(-3,-2,-1)
ks=np.stack(np.meshgrid(*([fftfreq(N)*N]*2+[rfftfreq(N)*N]),indexing='ij'))*3
freq=1+(ks**2).sum(0)
mask=freq<82.01
def ft(v):return rfftn(v,axes=axes,norm='forward')*mask
def inv(x):return irfftn(x,axes=axes,norm='forward',s=[N]*3)
def avg(v):return v.mean(axis=axes)
def calc(X,F,s,a,dummy):
 B=a+d*(2.28-2.68*a)
 x=X.copy()
 x[:,0,0,0]+=s*a
 g=freq*x+ft(inv(x)**3/6)
 w=-g+s*.02*F
 if dummy:
  x=X
  g=freq*x+ft(inv(x)**3/6)
  w[:,0,0,0]-=s*(B-a)/d
 m=x+d*w
 u=inv(x);y=inv(m);r=y-u
 G=(freq+.123)*m+ft(y**3/6)
 val=inv(G)
 mu=.2042355+d/4*(avg(val**2-inv(g)**2)+12.99*(avg(y*y)+.246))
 mu-=(avg(r**3*(y+u)+1.476*r*y)+3*.246**2)/24
 L=d/2*((freq+.123)*G+ft(y*y*val/2)+12.99*m)
 L-=ft((3*r*r*(y+u)+r**3+1.476*(r+y))/24)
 return np.stack([mu,2*d*avg(inv(L)**2)],axis=1)
ref=np.loadtxt(here.parent/'research045/threshold.csv',delimiter=',')
anchors=np.stack([np.load(here.parent/'research032'/('base%d.npz'%i))['a'] for i in range(8)])
idx=np.arange(-6,7)%old
I=np.arange(-6,7)%N
data=[]
for i,j,x in rows:
 X=np.zeros((N,N,7),complex)
 X[I[:,None],I]=x[idx[:,None],idx,:7]
 X*=mask
 F=ft((inv(1j*ks*X)**2).sum(0))
 for s in (-1,1):
  for dummy in (0,1):
   pts=np.cos(np.pi*(np.arange(31)+.5)/31)
   a=np.r_[.073*(1+pts),anchors[i,j]]
   if j in (0,32,63):a=np.r_[a,2.28/2.68*(1-.99732**np.arange(64))]
   val=calc(np.repeat(X[None],len(a),axis=0),F,s,a,dummy)
   coef=dct(val[:31],axis=0,type=2)/31
   coef[0]*=.5
   lo=coef[0]-abs(coef[1:]).sum(0)
   hi=2*coef[0]-lo
   assert (val[31:]>=lo-1e-12).all() and (val[31:]<=hi+1e-12).all()
   target=ref[(ref[:,0]==i)&(ref[:,1]==j)&(ref[:,2]==s)&(ref[:,3]==dummy)][0]
   err=abs(val[31:32]-[target[10],target[11]**2]).max()
   assert err<1e-11
   data.append([i,j,s,dummy,*lo,*hi,err])
v=np.array(data)
np.savetxt(here/'bounds.csv',v,delimiter=',')
print('max err',max(v[:,-1]),'widths',np.quantile(v[:,6:8]-v[:,4:6],[0,.5,1],axis=0))
print('min ell2',min(v[:,5]))
