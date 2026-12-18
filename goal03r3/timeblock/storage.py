"""Quadratic majorization with a nonuniform joint time norm. Synthetic test is separate."""
from pathlib import Path
import sys
import numpy as np
from window import F,R,rr,iv,root,hull,ticks,sample
sys.path.insert(0,str(root/'source_fix'))
import rebase
rebase.install()
sys.path.insert(0,str(root/'visible/profile'))
import joint_error as joint
sq=iv.sqrt
fees=(F('5.126e-6'),F('6.847e-6'))
grid=tuple(map(F,('.04','.065','.09','.11','.125','.145','.17','.2','.24','.3','.4','.55','.7','1')))
def candidate(E,P,Q,c,d,t):
    # Floating point candidates only, verified from scratch below.
    a,b,ks=joint.coeffs('.9',63)
    k=np.full(62,len(a)-1)
    w=np.ones(63)
    w[48:]=float(t)
    r=np.sqrt(E/63/w)
    for _ in range(35):
        x=np.zeros(64)
        z=np.zeros(63)
        for i in range(63):
            if i:
                vals=a*x[i]**2+b[i-1]
                k[i-1]=np.argmin(vals)
                z[i]=np.sqrt(vals[k[i-1]])
            x[i+1]=z[i]+r[i]
        u=x[48]+c
        v=x[48:].mean()+d
        g=np.zeros(64)
        g[48]=P*u
        g[48:]+=Q*v/16
        for i in range(62,0,-1):
            g[i]+=g[i+1]*a[k[i-1]]*x[i]/z[i]
        r=g[1:]*np.sqrt(E)/w/np.linalg.norm(g[1:]/np.sqrt(w))
    beta=np.max(g[1:]/(w*r))
    return x,ks[k],beta*1.00001,P*u*u+Q*v*v

def priced(E,P,Q,c,d,t,cand=None,verbose=False):
    if cand is None:cand=candidate(*[float(v.b) for v in (E,P,Q,c,d)],t)
    x,ks,beta,_=cand
    y=[R(float(v)) for v in x]
    assert len(y)==64 and min(y[48:])>0 and len(ks)==62
    h=y[48]+c
    u=sum(y[48:])/16+d
    w=[R(0)]*48+[Q*u/(16*v) for v in y[48:]]
    w[48]+=P*h/y[48]
    const=P*h*c+Q*u*d
    beta=R(float(beta))
    value=beta*E+const
    B=w[-1]
    margin=beta
    for i in range(62,0,-1):
        gain=beta*(rr(t) if i>=48 else 1)
        assert 0<B<gain
        margin=min(margin.a,(gain-B).a)
        k=int(ks[i-1])
        assert 40<=k<=90
        f=gain*B/(gain-B)
        value+=f*joint.layer(i,k)
        B=w[i]+joint.cap(k)*f
    assert 0<B<beta
    if verbose:
        print('storage thresholds',*map(int,ks))
        print('t, energy, gain, minimum margin, upper',t,E.b,beta,min(margin,(beta-B).a),value.b,flush=True)
    return value.b

def storage(forms,P=None,Q=None,verbose=True):
    iv.dps=44
    if P is None:P=2+1/(4*R('.13'))
    if Q is None:Q=4/R('1.7')
    assert P>0 and Q>0
    c,d=joint.losses(False)
    data=forms.charge(fees)
    rows=[]
    for t in grid:
        E=sum(hull(data,t,q) for q in range(2))
        cand=candidate(*[float(v.b) for v in (E,P,Q,c,d)],t)
        price=priced(E,P,Q,c,d,t,cand)
        rows.append((price,t,E,cand))
    best,t,E,cand=min(rows,key=lambda z:z[0])
    if verbose:
        print('certified grid',[(str(x),float(p)) for p,x,_,_ in rows])
        priced(E,P,Q,c,d,t,cand,True)
    rebase.guard()
    return best

def test():
    print('SYNTHETIC only')
    forms=sample()
    e,o=forms.pole(F(1))
    iv.dps=44
    P=2+1/(4*R('.13'));Q=4/R('1.7')
    c,d=joint.losses(False)
    data=forms.charge(fees)
    E=sum(data[F(1)])
    old=joint.storage(e,o,verbose=False)
    new=priced(E,P,Q,c,d,F(1))
    assert abs(float(old)-float(new))<1e-12
    best=storage(forms,P,Q)
    assert best<=new
    # The unrounded floating objective is a diagnostic at the proposed split.
    for t in (F(1,8),F('.3'),F(1)):
        E=sum(hull(data,t,q) for q in range(2))
        args=[float(v.b) for v in (E,P,Q,c,d)]
        x,ks,beta,cost=candidate(*args,t)
        upper=priced(E,P,Q,c,d,t)
        assert 0<cost<float(upper)*(1+1e-10)
        print('candidate on auxiliary recurrence / certified upper',t,cost,float(upper))
if __name__=='__main__':
    assert sys.argv[1:]==['--test']
    test()
