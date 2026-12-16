import numpy as np
from scipy.optimize import linprog
from stock import *
u,v=potential(.15,4)
T=np.r_[np.arange(110,150,.2),np.arange(150,200,.5),np.arange(200,351,5.)]
A=[]
for t in T:
 if t<150:
  a,b,R=target(t,u,v)
  A.append((a+b).min()/1e6-(.15 if t<136 else 0))
 else:A.append((.06249*t**4+250*max(0,.00025*t**3-1.954*t)**2)/1e6)
A=np.array(A)
def base(x):return (.0625*x**4+23*x*x+250*(.00025*x**3-1.954*x)**2)/1e6
def solve(s):
 J=base(s)-.33
 r=np.arange(110,s,.25)
 m=np.arange(150,280,1.)
 w=np.arange(0,200,.5)
 M,W=np.meshgrid(m,w)
 X=M+W
 V=(.06249*M**4+4*W**2/.000224)/1e6
 def fv(x):return 2*np.arccosh(np.maximum(1,x[:,None]/r))
 E=fv(T)-fv(np.array([s]))
 L=J-A
 x=np.arange(150,350)
 costs=np.array([(V+(X-a)**2*1000).min() for a in x])
 E2=2*(fv(x)-fv(np.array([s])))
 box=np.vstack([np.column_stack([E,np.zeros(len(E))]),np.column_stack([E2,-np.ones(len(x))])])
 upper=np.r_[-L-.06,costs-2*J]
 res=linprog(np.r_[np.zeros(len(r)),1],A_ub=box,b_ub=upper,bounds=(0,None),method='highs')
 if not res.success:return
 val=res.x[:-1]
 print(s,res.fun,list(zip(r[val>1.e-5],val[val>1.e-5].round(3))),flush=True)
for s in np.arange(136.2,141,.4):solve(s)
