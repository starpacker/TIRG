"""Pricing the zero-mode pair flow. Deterministic stress, no model proposal."""
from price_model import *
from scipy.optimize import differential_evolution
def f(x,y,b,z):
    a=x+y
    t=np.abs(x-y)/np.maximum(a,1e-300)
    d=t*t/(1-.4*t*t)
    return a*(b*d+z*d*d)
def point(U,V,R,X,Y,B,L,h,l,m,b=.0071,z=.026):
    M=np.minimum(U,V)
    G=np.maximum(np.maximum(-X,-Y),B*M)
    left=X+np.minimum(U,G)
    right=V-np.minimum(V,G)
    assert left.min()>-1e-10 and right.min()>-1e-10
    a=(left[0]+left[1]+right[0]+right[1])
    e=a/2
    value=C(e,L)+(f(*left,b,z)+f(*right,b,z))/np.maximum(a,1e-300)
    return value-h*X.mean(axis=0)**2-l*(X*X).mean(axis=0)-m*(Y*Y/R).mean(axis=0)
def worst(t,cb,U,V,R):
    def fun(x):
        x=x.reshape(4,-1)
        return -point(U,V,R,x[:2],x[2:],*t)
    result=differential_evolution(fun,[(x,1) for x in -np.r_[U,V].ravel()],seed=77,tol=1e-8,updating='deferred',vectorized=True)
    return -float(result.fun),result.x
def example(B,L=1.15):
    units=np.ones((2,1))
    for h,l,m in [(1.25,.24,.24),(1.2,.15,.17),(1.15,.1,.15),(1.15,.2,.25),(1.3,.1,.1),(1.2,.35,.15)]:
        print('B h l m price',B,h,l,m,round(170*h+381*(l+m),4),flush=True)
        for a in [0,.12,.25,.40]:
            U=np.array([1+a,1-a])[:,None]
            V=np.array([1-.5*a,1+.5*a])[:,None]
            R=np.array([1+.5*a,1-.5*a])[:,None]
            v,x=worst((B,L,h,l,m),None,U,V,R)
            print(a,round(v,7),x.round(5),flush=True)
if __name__=='__main__':
    for B in [.12,.20,.32]:example(B)
