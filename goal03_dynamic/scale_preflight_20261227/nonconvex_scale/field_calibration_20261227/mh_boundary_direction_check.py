"""Exact local endpoint-log-odds residual on the true extended R3 MH chain.
Deterministic fields only, no acquired trajectories.
"""
import numpy as np
from itertools import product
from mh_local_affine_check import model,state,idx,wave,K,field,restrict,h,g,logq,data
from mh_bridge_shape_descriptor import ebasis
def r(x,y):
    _,m=data(x,False);_,n=data(x,True)
    return logq(n,y)-logq(m,y)
def df(x,z):
    grad=lambda u:[field(3j*wave[:,j]*u) for j in range(3)]
    return 2*g*restrict(sum(a*b for a,b in zip(grad(x),grad(z))))
def dot(a,b):return np.vdot(a,b).real
def formula(a,x,b,k):
    E=ebasis(k);A=(a+b)/2-x;D=(b-a)/2
    delta=sum(dot(e,A)*e for e in E)
    xmid=x+delta;V,G,f=model(x);_,J,fp=model(xmid)
    dfv=fp-f;dG=J-G
    # Centre exact internal log-ratio at the neighbouring third midpoint.
    internal=lambda u:r(a,u)+r(u,b)-r(b,u)-r(u,a)
    phiI=internal(x)-internal(xmid)
    eps=a-x+h*G
    extra=.5*dot(f,delta)-.5*dot(dfv,eps)-h/2*dot(fp,dG)+h/2*dot(f,dfv)+h/4*dot(dfv,dfv)
    # Alternate exact internal polynomial.
    phialt=dot(delta,df(x,D))-dot(df(x,delta),D)+dot(delta,df(A,D))-.9*dot(delta,delta)*D[idx[(0,0,0)]].real
    assert abs(phiI-phialt)<2e-12,(phiI,phialt)
    left=lambda u:r(a,u)+r(u,b)-r(b,u)
    right=lambda u:r(a,u)-r(u,a)-r(b,u)
    # Reverse entire extended path swaps left and right with sign reversal.
    assert abs(left(x)-left(xmid)-phiI-extra)<2e-12
    assert abs(right(x)-right(xmid)+((r(b,x)+r(x,a)-r(a,x))-(r(b,xmid)+r(xmid,a)-r(a,xmid))))<2e-12
    # Gaussian fair passive decomposition, deterministic innovations defined by x,a,b.
    eta=(A+h*G)/np.sqrt(h);zeta=D/np.sqrt(h)
    m0=.5*dot(f,delta)-h/2*dot(fp,dG)+h/2*dot(f,dfv)+h/4*dot(dfv,dfv)
    # Df_delta orthogonal to third plane, hence eta3 does not enter.
    for e in E:assert abs(dot(e,dfv))<1e-12
    assert abs(extra-(m0-.5*np.sqrt(h)*dot(dfv,eta)+.5*np.sqrt(h)*dot(dfv,zeta)))<2e-12
    return abs(phiI),abs(extra),abs(phiI+extra)
if __name__=='__main__':
    for k in [(1,2,0),(2,1,0)]:
        out=[]
        for scale,phase in product([.8,1.6,3.,6.],[.1,.5,.8]):
            x=state(scale,phase);a=state(scale*.83,phase+.17);b=state(scale*1.15,phase-.24)
            out.append(formula(a,x,b,k))
        print('wave',k,'12 exact checks; max |interior|, |extra|, |boundary|',np.max(out,axis=0))
