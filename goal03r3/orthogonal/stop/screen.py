"""Diagnostic only. Binomial moment cone and Gaussian terminal projection."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from window_action import *
import numpy as np
from scipy.special import ndtr
from scipy.optimize import linprog
m=np.array([1.,.042764,.007452,.004655,.00587])
def tailbase(l):
    rows,_=prices()
    mm=polynomial(R(1))
    costs=[]
    for (x,q),(y,v) in zip(rows,rows[1:]):
        costs.append(sqrt(rr(y-x)*fourth(rr(y),mm)*rr(q-v)))
    costs[-1]+=costs[-1]*rr(rows[-1][1]/(2*(rows[-2][1]-rows[-1][1])))
    tail=sum(v for (x,_),v in zip(rows,costs) if float(x)<=.225 and float(x)>=l)
    return float(tail.b)
def term(u,k,l,center=.0,theta=1.):
    # E[(cosh(S)*(1+theta*(u^2-center)/2)+sinh(S)*u - k e^l)_+^2] e^-2l
    K=k*np.exp(l)
    a=1+theta*(u*u-center)/2
    x,y=.5*(a+u),.5*(a-u)
    d=K*K-4*x*y
    h=np.sqrt(np.maximum(d,0.))
    left=np.log(2*y/(K+h))
    right=np.log((K+h)/(2*x))
    def T(j):
        v=ndtr((left-2*l*j)/np.sqrt(2*l))+ndtr((2*l*j-right)/np.sqrt(2*l))
        return np.where(d>0,v,1)*np.exp(l*j*j)
    return np.exp(-2*l)*(x*x*T(2)+y*y*T(-2)+(2*x*y+K*K)*T(0)-2*K*(x*T(1)+y*T(-1)))
def res(theta=1.,center=.0,N=.02305758472684145):
    a,b=rms(R(0),R(theta))
    a=float(a.b)+max(0.,center/2-.042764/4)
    a-=0.042764/4
    b=float(b.b)
    phi=np.linspace(0,np.pi/2,200)
    return np.max(np.sqrt(np.cosh(.45)*(a+N*np.cos(phi))**2+np.sinh(.45)*(b+N*np.sin(phi))**2))
def best(test=False):
    x=np.linspace(0.,6.,1201)
    A=x[:,None]**(2*np.arange(5))
    rs=res()
    print('residue',rs)
    for l in [.04,.045,.048,.05,.055,.06,.07,.08,.09]:
        v=tailbase(l)
        choices=[]
        for k in np.arange(1.,1.6,.01):
            f=term(x,k,l)
            fit=linprog(m,A_ub=-A,b_ub=-f,bounds=[(0,None)]*5)
            q=fit.fun
            rho=np.sqrt(2*v+q)+rs
            cost=k*4.69+rho*23.49
            choices.append((cost,k,rho,q,fit.x))
        print('l',l,'tail',v,'best',min(choices,key=lambda row:row[0]))
if __name__=='__main__':best()
