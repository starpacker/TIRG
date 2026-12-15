"""Global displacement supremum via tensor Bernstein form."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from math import comb
def bern(x,y,n):
    # kth row bounds vector of powers co-varying in this interval
    return np.array([[sum(x**(j-i)*(y-x)**i*comb(j,i)*comb(k,i)/comb(n,i) for i in range(min(k,j)+1)) for j in range(n+1)] for k in range(n+1)])
def project(l,r,t=0):
    # on the final ray evaluate shifted power series
    if r is None:return np.array([[comb(j,k)*l**(j-k) if k<=j else 0. for j in range(9)] for k in range(9)])
    return bern(l,r,8)
def mat(grid):
    return np.vstack([project(d,k) for d,k in zip(grid,grid[1:]+[None])])
rad=[1/84,.08,.2,.337]
length=[0,.12,.23,.4,.7,1.2,2.,3.,5.,8.,13.,24.]
BB=np.vstack([bern(x,y,4) for x,y in zip(rad,rad[1:])])
DD=mat(length)
def coeff(g0,N,n,R,H,f,g,a=.05,b=4,c=10,L=.005,t3=.00343,t4=.00113,t5=.00003775):
    # m≥f+g*r, r=s²/d². H is negative-part Hessian/2
    P=np.zeros((5,9))
    P[0,:6]=[a*N,g0,H-a*f,t3,t4,t5]
    P[1,2:5]=[a*b*(N+2*n)-a*g,a*b*R,-a*b*f]
    P[2,4:7]=[a*c*(N+4*n)-a*b*g-a*L,a*c*R,-a*c*f]
    P[3,6]=-a*c*g-a*b*L
    P[4,8]=-a*c*L
    return P
def upper(C,A=BB,B=DD):
    z=A@C@B.T
    y=z[:,-8:].max()
    return np.inf if y>0 else z[:,:-8].max()
def bound(t,lim=(.045,.03,.011,.0022,.45,.29),a=.05,b=4,c=10):
    G,H,J,K,E,M=lim
    R=np.polynomial.polynomial.polyval(t,[.35,.35,.2,.07,.009,.0004])
    e=.23*t+.0201*t*t
    f5=.00003775
    g0=G+H*t+3*J*t*t+4*K*t**3+5*f5*t**4
    h=H/2+3*J*t+6*K*t*t+10*f5*t**3
    tri=J+4*K*t+10*f5*t*t
    quart=K+.00032*t
    mid=(g0+a*R,(E+e)**2,(M+e)**2,R,h)
    def p(m,s):return coeff(*mid,m,s,a,b,c,.005,tri,quart,f5)
    O=np.inf
    for j,(m,s) in enumerate([(.2+.04058*(6-t),(-.04058*2.974+(0 if t<=6 else .04))*(6-t)),(.5+.04058*(3-t),-.85+(-.04058*2.974+(0 if t<=3 else .04))*(3-t))]):
        O=min(O,upper(p(m,s),A2,B2))
    return O
r2=np.geomspace(1/84,.337,22)
A2=np.vstack([bern(x,y,4) for x,y in zip(r2,r2[1:])])
B2=mat(length+list(np.geomspace(40.,1.e5,20)))
if __name__=='__main__':
    for t in [0,.1,.25,.5,.75,1,1.25,1.5,2,2.5,3,3.5,4,5,6,7,8]:
        print(t,bound(t))
    for x in [3.4,3.8,4.1]:
        from scipy.special import ndtr
        grid=np.arange(.025,8.01,.025)
        d=np.array([bound(t) for t in grid])
        p=(ndtr(-x-grid+.025)-ndtr(-x-grid))*d
        print(x,p.sum(),p.reshape(8,-1).sum(1))
