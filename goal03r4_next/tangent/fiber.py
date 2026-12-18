"""Eliminate a complete coordinate of the static T4 field exactly up to scalar quadrature."""
from prep import *
from scipy.special import roots_hermitenorm
import argparse
def moments(x,n=32):
    assert (x[:,61]==0).all()
    # T4 cubic, one variable.
    f=(j1==61)|(j2==61)|(j3==61)
    a3=float(C[(j1==61)&(j2==61)&(j3==61),15][0])
    f0=np.where(f&~((j1==61)&(j3==61)))[0]
    l1=j1[f0];l2=j2[f0];l3=j3[f0]
    # All nonconstant pairs in the term x0 are conjugates.
    assert (l1+l2+l3==183).all() and (l2==61).all()
    d=(abs(x)**2-1/Q)@D[:,15]
    u=(x[:,j1]*x[:,j2]*x[:,j3]).real@C[:,15]
    l=L[15]+(abs(x[:,l1])**2)@C[f0,15]
    y=st.space(x)
    r=dot(x,x)
    c=np.mean(y**3,1)
    t=np.mean(y**4,1)
    a,w=roots_hermitenorm(n)
    m=a/np.sqrt(1.6)
    V=.3*(r[:,None]+m*m)-(m**4+6*m*m*r[:,None]+4*c[:,None]*m+t[:,None])/24
    p=np.exp(V)*(w/np.sqrt(2*np.pi))
    X=u[:,None]+l[:,None]*m+a3*m**3
    s=z[15]
    e=.5*(X**2-s)+(X**4-6*s*X**2+3*s*s)/24+d[:,None]+D[61,15]*m*m
    o=X*(1-s/2)+X**3/6
    w=p.sum(1)
    def summ(q):return np.sum(q*p,1)/w
    # Simple linear and quadratic zero-mode tangent ansatz.
    G=(1+r[:,None]*.5)*m+c[:,None]/6+m**3/6
    # exact first four basis columns
    q0=.5*(l*l)-s*l*l/4+D[61,15]
    b1=q0/(1+r*.5)
    b0=(l*u-b1*c/6)/(1+r*.5)
    V0=G*(b0[:,None]+b1[:,None]*m)-b1[:,None]
    return np.array([w,summ(e),summ(e*e),summ(o*o),summ((e-V0)**2),summ((b0[:,None]+b1[:,None]*m)**2),u,l]).T
def price(n,k):
    rng=np.random.default_rng(7920121)
    rows=[]
    for i in range(k//512):
        x=fourier(rng.standard_normal((512,123)))/np.sqrt(K+1.6)
        x[:,61]=0
        rows.append(moments(x,n))
    v=np.vstack(rows)
    w=v[:,0]/sum(v[:,0])
    print('order, fields, Z, mean, square RMS e,o, approx, b, u0,l',n,k,v[:,0].mean(),w@v[:,1],np.sqrt(w@v[:,2:6]),np.sqrt(w@v[:,6:]**2))
    print('zero-exact RMS, peak W*mean^2',np.sqrt(w@(v[:,1]**2)),max(v[:,0]*v[:,1]**2),flush=True)
if __name__=='__main__':
    for n in [16,48]:
        price(n,8192)
