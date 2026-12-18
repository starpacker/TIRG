"""Floating diagnostic for joint (B,V) envelope."""
from cubes import *
def table(delta):
    D={k:1/(q+delta) for k,q in K.items()}
    z=.19085*np.exp(.5*sum(np.log1p(delta/q) for q in K.values()))
    H=sum(D.values())
    print('tilt, Z, H',delta,z,H)
    B={}
    for x,u in D.items():
        for y,v in D.items():
            a=add(x,y);B[a]=B.get(a,0)+u*v
    T=np.linspace(0,100,10001)
    for k in I:
        def dot(x,y):return sum(a*b for a,b in zip(x,y))
        def w(p):return abs(dot(k,p))/dot(k,k)/K[p] if p in K else 0
        W={y:(w(sub(k,y))+w(add(k,y)))/2 for y in B}
        S=2*sum(W[y]*v for y,v in B.items())
        diag=8*sum(W[y]**2*v**2 for y,v in B.items())
        wick=48*sum(u**2*sum(v*W[sub(y,x)] for y,v in D.items())**2 for x,u in D.items())
        rho=max(v for y,v in W.items() if y!=(0,0,0))
        v0=W[(0,0,0)]
        D2=S*S+diag+wick
        def fee(m):
            off=v0*(T-H)**2
            R=np.minimum(np.maximum(0,24*(m-2)-off/rho),44*T*T)
            U=off+rho*R
            V=R+T*T
            return np.sqrt(m*(D2/z*np.max(U**(m-2)*np.exp(delta*T/2-V/24)))**(1/m)/4)
        print(k,'S,D2',round(S,4),round(D2,4),'norms',*[round(fee(m),5) for m in (2,3,4,5,6)])
if __name__=='__main__':
    for d in (.0,.3,.6,.7,1.):table(d)
