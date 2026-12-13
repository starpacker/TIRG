import numpy as np,runpy
from pathlib import Path
here=Path(__file__).resolve().parent
z=runpy.run_path(str(here.parent/'research020/reflect.py'))
from parity_reference import mix_front,dot,d
rows=[]
for k,(x,Z,U,*_) in enumerate(z['paths']):
 a=np.zeros(4)
 for n in range(64):
  b=a+d*(2.28-2.68*a)
  f,F,H=mix_front(x)
  y=x+d*f+np.sqrt(2*d)*Z[n]
  m,_,J=mix_front(y)
  t=U[n]<np.minimum(0,H-J+(dot(y-x-d*f,y-x-d*f)-dot(x-y-d*m,x-y-d*m))/(4*d))
  for s in [0,-1,1]:
   X=x.copy()
   X[:,0,0,0]+=s*a
   u,_,_=mix_front(X)
   v=u+s*.02*F
   for dummy in range(1+int(s!=0)):
    if dummy:
     X=x
     u=f
     v=v.copy()
     v[:,0,0,0]-=s*(b-a)/d
    for i,(xx,gg,xg,ww) in enumerate(zip(dot(X,X),dot(u,u),-dot(X,u),dot(v,v))):
     c=d*ww/4
     L=.175-(.00025*(.61*xx+.123*(np.sqrt(xx*gg)-xg)))
     r=L/2*np.exp(-c-.166*np.sqrt(2*c)/L) if L>0 else 0
     rows.append([4*k+i,n,s,dummy,xx,gg,xg,ww,L,r])
  a=np.where(t,b,a)
  x=np.where(t[:,None,None,None],y,x)
np.savetxt(here/'rows.csv',rows,delimiter=',',header='film,step,sign,dummy,xx,gg,xg,ww,L,r')
w=np.array(rows)
print(len(w),w[:,-2].min(),np.quantile(w[:,-1],[0,.5,1]))
print(w[w[:,-1].argmin()])
