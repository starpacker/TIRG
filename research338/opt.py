from pathlib import Path
from scipy.optimize import minimize
from scipy.special import roots_legendre
import numpy as np
root=Path(__file__).resolve().parents[1]
p=root/'research338'
y=np.loadtxt(p/'cost.csv',delimiter=',')
l=y[:,0]*.00064
f,g=y[:,1:].T/1e32
E=np.loadtxt(p/'excess.csv',delimiter=',')[:-1,1]/1e36
x,w=roots_legendre(100)
def terms(a,b,h):
 k=a-b
 y=10+(x+1)*(k-10)/2
 X=np.arccosh(np.exp(y[:,None]+l))
 prob=np.exp(-(X-2*l)**2/(4*l))+np.exp(-(X+2*l)**2/(4*l))
 front=np.sum((w*(y-k+np.expm1(k-y)))[:,None]*prob/np.tanh(X),axis=0)*(10-k)/2/np.sqrt(4*np.pi*l)+f
 t=np.maximum(0,l-b)
 back=np.r_[0,np.cumsum(E[:-1]*np.diff(np.exp(t/h)-np.exp(-t)))]*np.exp(k)+g
 return (1+h)*front.min()+back.min(),int(y0[front.argmin()]),int(y0[back.argmin()])
y0=y[:,0]
def opt(a):
 r=min([minimize(lambda z:np.log(terms(a,*z)[0]),[b,.10],bounds=[(.256,.52),(.02,.4)],method='Nelder-Mead') for b in [.265,.365,.44]],key=lambda z:z.fun)
 b,h=r.x
 b=y0[np.abs(l-b).argmin()]*.00064
 print(a,round(b/.00064),h,terms(a,b,h))
if __name__=='__main__':
 for a in [1.762,3.487,2.111,3.99]:opt(a)
