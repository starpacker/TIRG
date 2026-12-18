"""Independent matrix check of all 20 field columns at fixed real centers."""
from plan import *
import numpy as np
from engine import prepare
k=np.array(wave)
# Independent grid, ordering irrelevant for algebraic values.
a=np.array([tuple((t+g/2)/9 for t in p) for g in [0,1] for p in product(range(9),repeat=3)])
A=2*np.pi*a[:,None,:]*abs(k[None,:,:])
P=np.where(k[None,:,:]==0,1.,np.sqrt(2)*np.where(k[None,:,:]>0,np.cos(A),np.sin(A))).prod(-1)
P0=P.T/len(P)
assert np.max(abs(P0@P-np.eye(123)))<2.e-14
h=1.e-3
s=np.sqrt(.002)
B=s*s*123
C=s*s*sum(Q)
U=s*s*sum(Q**2)
K=Q-1
F=Q[:,None]*P0
def mode(v):
    t=a@v*2*np.pi
    return np.stack([np.sqrt(2)*np.cos(t),np.sqrt(2)*np.sin(t)],axis=-1)
def evaluate(x):
    X=P@x
    G=Q*x+P0@(X**3)/6
    # Use Fourier derivatives, independent of x(Q-1)x product.
    R=np.zeros(len(X))
    for axis in range(3):
        mask=np.where(k[:,axis]==0,0.,np.sqrt(2)*np.where(k[:,axis]>0,-np.sin(A[:,:,axis]),np.cos(A[:,:,axis])))
        for j in range(3):
            if j!=axis:
                mask*=np.where(k[:,j]==0,1.,np.sqrt(2)*np.where(k[:,j]>0,np.cos(A[:,:,j]),np.sin(A[:,:,j])))
        R+=(mask@(3*abs(k[:,axis])*x))**2
    theta=np.sqrt(h/2)*.02*(P0@R)
    theta*=min(1,np.sqrt(.55/32)/max(np.linalg.norm(theta),1.e-100))
    ans=[.3*x@x-np.mean(X**4)/24,theta@theta]
    m=x-h*G
    M=P@m
    l=P@(Q*m)
    r=M-X
    moments=[np.ones_like(M),M]
    for j in range(2,9):
        moments.append(M*moments[-1]+B*(j-1)*moments[-2])
    _,_,t,u,y4,_,y6,_,y8=moments
    mu=h*(np.sum((Q*m)**2)+U-G@G)/4
    mu+=h*np.mean(l*u+3*C*t)/12
    mu-=np.mean((M+X)*r**3+6*B*M*r+3*B**2)/24
    c=s*(h*Q**2*m/2+h*(F@u)/12+P0@(h*(l*t+2*C*M)/4-(2*u-3*X*t+X**3)/12))
    r0=h*h*l-h*r
    v=h**4*U-2*h**3*C+h*h*B
    cv=h*h*C-h*B
    py=t*(r0**2+v)+4*M*r0*cv+2*cv**2
    up=h*h*sum(Q**2)**.5*y4.mean()**.5+(123*py.mean())**.5
    pair=h**2*(h*h*sum(Q**3)*t.mean()+sum(Q**2)*np.mean(M*r0+cv))
    beta=((h**4*sum(Q**4)+2*pair+up**2)/2)**.5
    tb=t.mean()
    Z=t*(P@(P0@u))+6*s**2*123*tb*M
    j1=h*s/24
    Q6=j1*(np.mean(Z**2)**.5+6*s**2*123*t.std()*np.max(abs(M))+6*s**4*7009*np.linalg.norm(m))
    J=h*h*123**.5*(y8.mean()**.5/4+3.331*y4.mean()**.25*y6.mean()**.5/6)
    def direction(d):
        i=P@d
        j=P@(Q*d)
        return h*h*(np.linalg.norm(Q**2*d)+(82*np.mean(y4*i*i)**.5+np.mean(y4*j*j)**.5)/2)+np.mean(py*i*i)**.5+J*np.linalg.norm(d)
    alpha=np.linalg.norm(c)
    d=c/max(alpha,1.e-12)
    ans.extend([mu,alpha,beta,h*y6.mean()/144,Q6,J,direction(d)])
    # Re-expand E[P(x,m+a d sigma+sigma xi)] as a polynomial inferred
    # from analytic values. This checks Hermite normalization independently.
    def displaced(a):
        w=m+s*a*d
        Y=P@w
        g=Y-X
        L=P@(Q*w)
        p=h*(np.sum((Q*w)**2)+U-G@G)/4
        p+=h*np.mean(L*(Y**3+3*B*Y)+3*C*(Y**2+B))/12
        p-=np.mean((Y+X)*g**3+6*B*Y*g+3*B**2)/24
        return p
    xpoly=np.arange(-2,3)*2.
    pars=np.linalg.solve(np.vander(xpoly,5,increasing=True),np.array([displaced(a) for a in xpoly]))
    ans.extend(pars[2:])
    for pair in ([1,2,0],[2,1,0]):
        L=P0@np.hstack([mode(v) for v in ([1,0,0],[1,1,0],pair)])
        d=theta-L@(L.T@theta)
        u=P@d
        eps=j1*(6*s**2*123*t.std()*np.mean((u*M)**2)**.5+6*s**4*7009*np.linalg.norm(m)*np.linalg.norm(d))
        ans.extend([d@d,direction(d),d@c+j1*np.mean(Z*u),eps])
    return ans
def main():
    n=np.arange(1,124)
    y=np.sin(.71*n*n+.356*n)/np.sqrt(Q+.6)
    w=np.cos(.25*n*n-.47*n)/np.sqrt(Q+.6)
    x=np.stack([y,w,y+w,y-w,1.6*y,1.6*w,.15*(y+w),(k==0).all(-1)])
    f,done=prepare()
    try:actual=f(x)
    finally:done()
    expect=np.stack([evaluate(t) for t in x])
    for j,err in enumerate(np.max(abs(actual-expect),axis=0)):
        print(j,f'{err:.4g}',f'{actual[0,j]:.11g}',f'{expect[0,j]:.11g}')
    assert np.allclose(actual,expect,rtol=1.e-12,atol=1.e-12)
if __name__=='__main__':main()
