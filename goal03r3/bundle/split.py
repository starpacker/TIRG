"""Approximate LP for choosing A hinge locations. All inequalities checked separately."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from math import exp
from probe import xs,rs,excess
def pick(kappa=.00105):
    # Hypothetical prices in micro-units
    t=np.array([.74,.8,.85,.9,.95,1.,1.05,1.1,1.16,1.2,1.25,1.35,1.45,1.55,1.65,1.8,2,2.3,2.8,3.041501])
    cost=np.array([730,540,430,355,300,251,210,170,143,127,110,90,78,70,64,53,46,33,17,13.129])
    y=np.arange(.35,12,.002)
    q=np.exp(-y/2)
    lam=1/(np.exp(1.37)-1)
    z=lam*np.cosh(np.minimum(y/2,1.74))
    v=np.sqrt(1+2*lam+z*z)-z
    d=1+q*q-2*q*v
    a=np.maximum(0,y[:,None]-t)
    H=a+np.expm1(-a)
    ans=linprog(np.r_[kappa*1e6,cost],-np.column_stack((d,H)),-y*(1-q*q),np.r_[0,np.ones(len(t))][None],[1])
    print(ans.fun,ans.x[0],[(s,float(x)) for s,x in zip(t,ans.x[1:]) if x>1e-6])
    return t,cost
def rev():
    import csv
    with (Path(__file__).resolve().parents[2]/'research340/cost.csv').open() as f:tbl={int(i):int(v)/1e32 for i,u,v in csv.reader(f)}
    for u in np.arange(.9,1.61,.1):
        best=(999,)
        for b in np.arange(.255,.351,.005):
            for h in np.arange(.055,.226,.01):
                for d in (900,1250,1800,2500):
                    x=np.r_[b,xs[(xs>b)&(xs<d*.00064)],d*.00064]
                    W=np.exp(u-b)*(np.exp((x-b)/h)-np.exp(b-x))
                    loss=(np.diff(W)@excess(x[:-1])+tbl[d])*1e6
                    t=u-b
                    price=np.interp(t,[.5,.6,.7,.8,.9,1,1.2,1.3],[500,340,250,170,120,87,74,67])
                    best=min(best,(loss+(1+h)*price,b,h,d,loss))
        print(u,best)
if __name__=='__main__':
    pick()
    rev()
