from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
def one(i,k):
 s,h,w,l,m=np.loadtxt(here/f'film{i}_{k}.txt').T
 raw=np.logaddexp(l[0],-l[0])-np.log(2)-m[0]
 shift=h[1:3]-h[0]
 stay=-np.expm1(np.minimum(0,np.log(2)+h[3:]-h[0]))
 value=(np.exp(np.minimum(np.log(2),shift)+w[1:3])+stay*np.exp(s[3:]*l[0]-m[0])).mean()
 def lc(x):return np.logaddexp(*x)-np.log(2)
 flag=lc(shift);vis=lc(w[1:3])
 print(i,k,'stay',stay,'flag',shift,'cost',w[1:3])
 return raw,np.log(value),flag,vis
v=[]
for i in range(8):
 p,a,u,x=one(i,0)
 q,b,t,y=one(i,1)
 v.append([u-t,x-y,a-b,(np.exp(a)-np.exp(b))*(a-b)/(np.exp(p)+np.exp(q))])
v=np.array(v)
print(v)
print('rms',np.mean(v*v,0)**.5,'mean',v[:,-1].mean())
