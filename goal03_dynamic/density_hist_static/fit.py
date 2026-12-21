"""Optional floating choice of rows. Costs are checked separately."""
from score import *
from scipy.optimize import minimize
from functools import cache
def fit(cam,s,mode):
    b=fields(cam,s,9,9,mode)
    O=obs(cam)
    G={(k,l):source(cam,s,b,k,l)for k in O for l in O}
    T=[]
    for k in O[:3]:
        a=G[k,neg(k)].copy();a.update(G[neg(k),k])
        T.append(a)
    m=np.zeros(3)
    E=np.zeros((3,3))
    for i,a in enumerate(T):
        m[i]=float(sum(center(canon(bytes(idx[p]for p in h)))*z for h,z in a.items()))
        for j,c in enumerate(T):
            E[i,j]-=float(cov(a,c))/6
    for i,k in enumerate(O):
        for j,l in enumerate(O):
            E[j%3,j%3]+=float(cov(G[k,l]))/2
            E[i%3,j%3]+=float(cov(G[k,l],G[l,k]))/2
    D=np.array([float(score(cam,s,{k:b[k],neg(k):b[neg(k)]})[-1])for k in O[:3]])
    def fun(x):
        return -(x@m*5/6-np.sqrt(x@E@x*(1+float(sigma)**2)*5/6))/np.sqrt((x*x)@D)
    z=minimize(fun,np.ones(3))
    print(cam,s,mode,m,E,D,z.x/z.x[0],fun(np.ones(3)),z.fun,flush=True)
if __name__=='__main__':
    for s in (-1,1):
        for mode in ('hid','all'):fit('A',s,mode)
