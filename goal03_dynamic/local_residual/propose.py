"""Floating proposals only for powers and two momentum weights."""
from baseline import *
import sys
from functools import cache
from math import comb,factorial
import numpy as np
from scipy.optimize import minimize
from itertools import combinations_with_replacement
data=load('local_residual/bins')
bins=data['blocks']
N=np.array(data['counts'])
base=load('local_residual/baseline')
cost=[float(base['gaussian'])]+[float(base['terms'][str(i)]['upper']) for i in (1,2)]+[sum(float(base['terms'][k]['upper']) for k in ('3,0','3,1')),float(base['terms']['4,0']['upper'])]
@cache
def table(j,axis):
    a=np.zeros((5,5,len(N),9*j+1))
    for m in range(5-j):
        for t,row in enumerate(bins[f'{j}_{m}']):
            for i,e,k,z in row:
                if i==axis:a[m,t,k,e]+=z/data['grid']
    return a
@cache
def budget(p):
    t=load('tilted/checked')
    h=load('tilted/mixed') if p>2 else load('burn_stein/transfer')
    lines=t.get(str(p),{'rows':[]})['rows']+load('strong_angular/supports')[str(p)]
    u=h[str(p)]
    A=[[float(F(u['s'])**-p),0],[0,float(1/F(u['steps']['1']['gradient']))]]
    A.extend([float(1/F(x)),float(1/F(y))]for *_,x,y in lines)
    B=np.array(A)
    v=[]
    for i,j in combinations_with_replacement(range(len(B)),2):
        M=B[[i,j]]
        if abs(np.linalg.det(M))<1.e-8:continue
        x=np.linalg.solve(M,np.ones(2))
        if min(x)>-1.e-10 and np.max(B@x)<1+1.e-8:v.append(x)
    return np.array(v)
def power(p,z):
    a=int(p+1.e-10)//2*2
    w=(p-a)/2
    y=np.max(budget(a)@np.array([z,1]))
    if w>1.e-8:y=y**(1-w)*np.max(budget(a+2)@np.array([z,1]))**w
    return y
def priced(j,x,z,p,i):
    a=table(j,i)
    if not j:return a[...,0]
    return a @ (power(p,z)/(z+np.arange(1+9*j)*9/j))**(2*x)
def norm(j,k,r,axis,x,z,w):
    alpha=1-1/r
    p=(j+k)/alpha
    u=priced(j,x,z,p,axis)
    v=priced(k,alpha-x,w,p,axis)
    A=np.zeros(9)
    for m in range(5-j):
        for n in range(5-k):
            for h in range(min(m,n)+1):
                y=u[m,m-h]@(v[n,n-h]/N)
                A[m+n-2*h]+=max(0,y)**.5*comb(m,h)*comb(n,h)*factorial(h)
    return np.polynomial.hermite_e.hermepow(A,r)[0]**(1/r)

def solve(j,k):
    best=(cost[j]*cost[k],0,0,0,0,0)
    for r in (2,4,6,8,10):
        alpha=1-1/r
        if not j and r>2:continue
        if (j+k)/alpha>14+1.e-10:continue
        for axis in ([1] if j!=k else [0,1,2]):
            def obj(v):
                x,y,z=v
                return norm(j,k,r,axis,x,np.exp(y),np.exp(z))*1.e6
            x0=alpha*j/(j+k)
            bounds=[(alpha-.5,.5 if j else 0),(-5,3),(-5,3)]
            res=minimize(obj,[x0,-1,-1],bounds=bounds,method='L-BFGS-B')
            x,y,z=res.x
            best=min(best,(res.fun/1.e6,r,axis,round(x*1000),round(np.exp(y)*10000),round(np.exp(z)*10000)))
    print(j,k,cost[j]*cost[k],best,file=sys.stderr,flush=True)
    return best
if __name__=='__main__':
    print(json.dumps({str(j)+str(k):solve(j,k)[1:] for j,k in combinations_with_replacement(range(5),2) if j+k},indent=1))
