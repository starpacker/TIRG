"""Conditional symmetric bridge shape transport for two deterministic hidden paths.
Actual R3 accepted densities; hypothetical mixture weights only. No new paths sampled.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from mh_bridge_shape_descriptor import edge,ev,oscillation,add,mul,shift,rad,idx,state
k=(2,1,0);ki=idx[k];kj=idx[tuple(-np.array(k))]
ws=[state(s,p)for s,p in [(.8,.2),(1.0,.5),(1.2,-.3)]]
for w in ws:w[ki]=w[kj]=0
anchors=np.array([[.12,-.1],[.09,.02]])
center=np.array([.105,-.04]);r=.09
edges=[edge(ws[0],ws[1],k),edge(ws[1],ws[2],k)]
def shifted(amp,kind):
    v=[w.copy()for w in ws]
    if kind=='common_zero':
        for w in v:w[idx[(0,0,0)]]+=amp
    else:
        l=idx[(1,0,0)];j=idx[(-1,0,0)]
        for i,w in enumerate(v):
            w[l]+=amp*(1+.3*i)/np.sqrt(2);w[j]=w[l].conjugate()
    return [edge(v[0],v[1],k),edge(v[1],v[2],k)]
def shape(E,z):
    x=np.r_[anchors[0],z];y=np.r_[z,anchors[1]]
    return ev(E[0][0],x)-abs(ev(E[0][1],x))/2+ev(E[1][0],y)-abs(ev(E[1][1],y))/2
nodes,weights=leggauss(45);zs=np.array(np.meshgrid(center[0]+r*nodes,center[1]+r*nodes,indexing='ij')).reshape(2,-1).T
W=np.outer(weights,weights).ravel()*r*r
def prob(E):
    l=np.array([shape(E,z)for z in zs]);p=np.exp(l-l.max())*W;return p/p.sum()
p0=prob(edges)
for kind in ('common_zero','low_leg_shift'):
 for amp in (.01,.05,.1):
    E=shifted(amp,kind);p1=prob(E)
    b1,*_=oscillation(edges[0],E[0],np.r_[anchors[0],center],(0,0,r,r))
    b2,*_=oscillation(edges[1],E[1],np.r_[center,anchors[1]],(r,r,0,0))
    bound=(b1+b2)**2/8
    # Two hypothetical hidden weight distributions p=(.8,.2),q=(.2,.8)
    # Match .2 each, transport only .6 of component 0 to 1.
    p=.8*p0+.2*p1;q=.2*p0+.8*p1
    kl=np.sum(p*np.log(p/q));direct=np.sum(p0*np.log(p0/p1))
    assert kl<=.6*bound+1e-11 and direct<=bound+1e-11
    # hidden-dependent non-negligible polynomial difference supports (diagnostic)
    diff=add(edges[0][0],mul(-1,E[0][0]))
    dp=[a for a,v in diff.items()if abs(v)>1e-11]
    mx=max(map(sum,dp),default=0)
    assert mx<=4
    print(kind,amp,'shape_KL_bound',bound,'single_pair_KL',direct,'mix_KL',kl,'mixture_transport_upper',.6*bound,'hidden_diff_degree',mx,'support',len(dp))
