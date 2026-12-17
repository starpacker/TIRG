"""Floating sensitivity for the projected drift price only. No confidence claim."""
import coupled as c
import secondary as D
from scipy.optimize import linprog
from scipy.special import ndtr
import numpy as np
from math import factorial
def screens(precision=100):
    K=np.exp(np.arange(0.,4.01,.1))
    m=np.array([1.,.042764,.007452,.004655,.00587])
    z=np.arange(0,4.,1/precision)
    A=z[:,None]**(2*np.arange(5))
    b=z+1/precision
    B=np.stack([sum((t*b)**j/factorial(j) for j in range(5)) for t in [1,-1]])[:,:,None]
    x=np.log(K/B)
    def grid(cost):
        if cost==0:return np.maximum(0,B-K)**2
        f=lambda a:ndtr((a*cost-x)/np.sqrt(2*cost))
        return B*B*np.exp(2*cost)*f(3)-2*B*K*f(1)+K*K*f(-1)
    for age in (48,52,56,60,63):
        end=(age-48)*.9/64
        g=grid(end).mean(0)
        limit=sum(4**j/factorial(j) for j in range(5))**2/4**8*np.exp(2*end)
        price=[]
        for row in g.T:
            v=linprog(m,A_ub=-A,b_ub=-row,bounds=[(0,None)]*4+[(limit,None)],method='highs')
            price.append(v.fun)
        H=(np.sqrt(price)+np.exp(end)*.025)**2
        print('age, deterministic excess at 0,1,2,3,4',age,H[::10],flush=True)
        if age==48:
            test(K,np.sqrt(H))
def test(K,r):
    total=0
    for m in (1,2):
        for i in D.J:
            L=([42,32,22] if m==1 else [2,3,6])[i]
            u=np.arange(1,385)/6
            p=np.array([float(D.marginal(i,m,j,6).b) for j in range(384)])
            v=(L/(u/m)**m)[:,None]
            score=(r+np.maximum(0.,K-v/2)*np.sqrt(p[:,None]))**2
            gate=np.where(v>=2*K,1.,np.minimum(1.,4*K*np.maximum(0.,v-K)/(v*v)))
            score=np.minimum(score,r*r/np.maximum(gate,1e-24))
            # Optimistic stand-in for the old large-k envelope, diagnostic only.
            score=np.minimum(score.min(1),np.minimum(1.2,p**.65*3))
            P=(np.diff(np.r_[0.,(u/m)**(2*m)])@score)**.5
            print('sector i, p',m,i,P)
if __name__=='__main__':screens(50)
