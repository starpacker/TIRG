from pathlib import Path
import numpy as np
from scipy.optimize import linprog
root=Path(__file__).resolve().parents[1]
exec((root/'research232/search.py').read_text().split("if __name__=='__main__'")[0].replace('range(15)','range(38)').replace('return val.max()*Y','return val*x**4 #'))
x=np.arange(.002,4,.002)
F=obj([.72,.3266,.80888,.03612,.07535,0])
w=np.arange(7.,33.,.25)
m=.052368/128
a=w*w*m
cost=1-np.exp(-64*a)-w*w*.000146*(-np.expm1(-64*a))/(-np.expm1(-a))
A=np.column_stack([x**2,x**4,np.cos(x[:,None]*w)-1+x[:,None]**2*w*w/2])
c=np.r_[.052368,.013335,w*w*.052368/2-cost]
res=linprog(c,-A,-1e6*F,bounds=(0,None))
res.fun/=1e6;res.x/=1e6;print(res.fun,.001154*.052368+.07359*.013335,res.x[:2])
print([(i,b,j) for i,b,j in zip(w,cost,res.x[2:]) if j>0])


