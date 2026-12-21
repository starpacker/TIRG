from paired import *
import os,math
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
def polar(fun,n):
    X=np.eye(n)
    val=np.zeros((n,n))
    f=lambda y:float(fun(*list(map(int,y))))
    val[0,0]=f(X[0,1:])
    for i in range(1,n):
        p=f(X[i,1:]);q=f(-X[i,1:])
        val[i,i]=(p+q)/2-val[0,0]
        val[i,0]=val[0,i]=(p-q)/4
        for j in range(1,i):
            val[i,j]=val[j,i]=(f(X[i,1:]+X[j,1:])-f(X[i,1:]-X[j,1:])-val[0,j]*4)/4
    return val
a=polar(radius,5);b=polar(camera,4);g=np.asarray(Gap,dtype=float)



N=np.asarray(cost,dtype=float)
cs=[]
for n in range(6,11):
    x=[]
    for block in [read('density_adjoint4/fixed'),cam]:
        x.append({i:math.sqrt(u/1e24)for i,_,u in block['hist'].get(str(n),[])})
    u=[]
    for j in sorted(set(x[0])|set(x[1])):
        lam=2.974*n+9*j
        if lam>144:
            c=x[0].get(j,0)*math.sqrt(lam)/(2*float(k0)*(lam*(1+float(ell0/k0))-144))
            d=x[1].get(j,0)*math.sqrt(lam)/(2*float(k1)*(lam*(1+float(ell1/k1))-144))
            u.append([0,c,d])
        else:
            c=x[0].get(j,0)/(2*float(ell0)*math.sqrt(lam))
            u.append([c,0,0])
    cs.append(np.array(u).reshape(-1,3))
def f(h,q,N):
    aa=h[0]
    if aa<=0 or aa>=1:return 1e3
    x=np.r_[1.,h[1:5]]
    y=np.r_[1.,h[5:8]]
    z=np.r_[1.,h[2:]]
    m=(1-aa)*(x@a@x)+aa*(y@b@y)-aa*(1-aa)*(z@g@z)
    r=0
    for w,T in zip(N,cs):
        s=np.abs(T@np.array([x[2],(1+x[3]),0]))
        u=np.abs(T[:,2]*(1+y[2]))
        r+=w*np.linalg.norm((1-aa)*s+aa*u)
        m-=aa*(1-aa)*np.sum((s-u)**2)
    if m<=0:return 1e3
    return r+math.sqrt(m*(N@N+q/(aa*float(p))))
def suggest(q,n=cost):
    N=np.array(n,dtype='d')
    assert len(N)==5 and q>0 and min(N)>=0
    fit=minimize(f,np.array([.15,float(v),float(l),float(t),float(s),0.,0.,0.]),args=(float(q),N),method='BFGS')
    return [round(float(x)*10**8)for x in fit.x]
if __name__=='__main__':
    from paired import evaluate
    print('camera',np.linalg.solve(b[1:,1:],-b[0,1:]))
    for q in Q:
        z=suggest(q)
        print(q,z,evaluate(q,z)[1]['total'])
