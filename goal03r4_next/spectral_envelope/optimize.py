"""Design only. A time-diagonal innovation weight with an odd terminal resolvent."""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
here=Path(__file__).resolve().parent
T=48
rho=.11729928
penalty=1.75
x=np.unique(np.r_[np.linspace(0,.9999,14),1-np.geomspace(1e-4,.25,32),1])
def edge(k):
    a=k/3200
    return np.array([[np.cosh(a)-1,np.sinh(a)],[np.sinh(a),np.cosh(a)-1]])
def tail_data(k):
    p=here/'layers.tsv'
    if p.exists():
        return np.loadtxt(p)[k-40,1:]
    return np.zeros(T-1)
def design(k=50,L=7):
    A=edge(k)
    u=tail_data(k)
    t=np.linspace(-1,1,T-1)
    P=np.polynomial.chebyshev.chebvander(t,L-1)
    re=8*.000103678605638+np.sqrt(48)*.000000497
    ro=8*.000220365286921+np.sqrt(48)*.000000958
    price=np.array([re**2,ro**2])
    def expand(z):
        eta=z[:2]*50
        W=np.exp(P@z[3:].reshape(L,2))
        return eta,W,z[2]*.02
    def cost(z):
        eta,W,c=expand(z)
        e=price@eta+u@np.max(W,1)
        d=np.zeros_like(W)
        d[np.arange(T-1),np.argmax(W,1)]=u
        return e*1.e5,np.r_[price*50,0,(P.T@(d*W)).ravel()]*1.e5
    cache=[None,None,None]
    def evaluate(z):
        if np.array_equal(cache[0],z):return cache[1:]
        eta,W,c=expand(z)
        # p_{j+1}=xp_j/(1-R_j p_j)+1/eta+(1-x)/W_j
        n=len(x)
        X=x[:,None]
        p=np.broadcast_to(1/eta,(n,2)).copy()
        factors=[]
        for w in W:
            r=A@w
            gap=1-r*p
            # Smooth surrogate outside the design region. Final test does not use this.
            gap=np.maximum(gap,.05)
            f=p/gap
            factors.append((X/(gap*gap),X*f*f,-(1-X)/(w*w)))
            p=X*f+1/eta+(1-X)/w
        # lower variational constraint:
        # omega + b/(rho+c)=1 ; omega + b/c=1.75
        b=(penalty-1)*c*(rho+c)/rho
        omega=1-(penalty-1)*c/rho
        target=np.full_like(p,omega)
        target[:,1]+=b/(c+1-x)
        vals=target-p
        grad=np.zeros((n,2,len(z)))
        grad[:,:,2]=-.02*(penalty-1)/rho
        grad[:,1,2]+=.02*((penalty-1)*(rho+2*c)/rho-b/(c+1-x))/(c+1-x)
        fac=np.ones_like(p)
        dw=np.zeros((T-1,n,2,2))
        total=np.zeros_like(p)
        for j in range(T-2,-1,-1):
            u0,v,q=factors[j]
            total+=fac
            dw[j]=(fac*v)[:,:,None]*A+(fac*q)[:,:,None]*np.eye(2)
            fac*=u0
        total+=fac
        grad[:,:,:2]=(50*total/(eta*eta))[:,:,None]*np.eye(2)
        grad[:,:,3:]=-np.einsum('jnsq,jq,ji->nsiq',dw,W,P,optimize=True).reshape(n,2,-1)
        cache[:]=[z.copy(),vals.flatten(),grad.reshape(n*2,-1)]
        return cache[1:]
    z=np.zeros(3+2*L)
    z[:5]=[1.8,1.55,1.5,.4,.4]
    constraints={'type':'ineq','fun':lambda z:evaluate(z)[0],'jac':lambda z:evaluate(z)[1]}
    bounds=[(.65,4),(.4,4),(.05,5.)]+[(-2,2)]*(2*L)
    ret=minimize(cost,z,jac=True,bounds=bounds,constraints=constraints,method='SLSQP',
                 options={'ftol':2.e-10,'maxiter':450})
    eta,W,c=expand(ret.x)
    print('K status cost eta c terminal gap W endpoints',k,ret.success,ret.fun,eta,c,evaluate(ret.x)[0].min(),W[0],W[-1],flush=True)
    return ret,eta,W,c
if __name__=='__main__':
    for k in [45,47,50,53,55]:design(k)
