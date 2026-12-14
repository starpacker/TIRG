from itertools import product
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import expm
K={k:9*sum(i*i for i in k) for k in product(range(-3,4),repeat=3) if sum(i*i for i in k)<=9}
m=brentq(lambda a:a-.5*sum(1/(1+a+v) for v in K.values()),0,10)
def w(i,j):return -9*sum(x*y for x,y in zip(i,j))
def change(k,a):
    q=lambda i:1+a+K[i]
    vals=[]
    for i in K:
        j=tuple(x-y for x,y in zip(k,i))
        if j not in K:continue
        l=tuple(-x for x in k)
        h=q(i)+q(j)+q(l)
        c=2*(w(i,j)*q(l)+w(j,l)*q(i)+w(i,l)*q(j))/(q(i)*q(j)*q(l))
        A=np.array([[-2*q(k),2*w(i,j),0],[0,-h,c],[0,0,0]])
        vals.append([(expm(A*t))[0,2] for t in [.048,.052,.056,.060,.064]])
    vals=np.array(vals)
    d=vals[:,-1]-vals[:,0]
    print(k,a,vals.sum(0),d.sum(),abs(d).sum(),.0004*d.sum())
if __name__=='__main__':
    for a in [0,m]:
        for j in range(3):change((1,j,0),a)
