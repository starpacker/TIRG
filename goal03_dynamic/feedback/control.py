"""Propose a bounded deterministic control and certify its continuous time cost."""
from cost import *

def suggest(sensor,n=64,m=50):
    import numpy as np
    # Dynamic programming only generates candidates, individual rows use midpoint costs.
    c={k:float(v) for k,v in cost_terms(sensor).items()}
    scale=float(J*exp(J*(F('.008')*M/F('.9514')-1)))
    L=np.array([float(loss(F(i,m))) for i in range(m+1)])
    a=np.arange(m+1)[None,:]
    r=float(up(visible()))
    values=np.zeros(n*m+1)
    steps=[]
    for t in reversed(range(n)):
        x=np.arange(t*m+1)[:,None]
        u=scale*(x+a*.5)/(m*n)
        g,v=err(c,u)
        f=(values[x+a]+L+2*r*g+g*g+v*v+2*v*np.sqrt(L))
        steps.append(f.argmin(axis=1))
        values=f.min(axis=1)
    z=0
    y=[]
    for b in reversed(steps):
        j=int(b[z]);y.append(j);z+=j
    return dict(den=m,counts=y)

def proof(sensor,params,refine=8):
    c=cost_terms(sensor)
    d=params['den']
    aa=[F(v,d) for v in params['counts']]
    n=len(aa)*refine
    assert n and all(0<=y<=1 for y in aa)
    # Put all time steps onto the common fixed-point grid, rounding costs up.
    r=up(visible())
    f=F('.008')*M/F('.9514')-1
    assert f>0
    u=base=cross0=tail=F()
    for a in aa:
        l=loss(a)
        for i in range(refine):
            u=round_up(exp(f*J/n)*(u+a*J/n))
            # Since the exponential rate is positive the convolution is increasing.
            z,w=err(c,u)
            base+=round_up(l)
            cross0+=round_up(2*(r*z+up(l)*w))
            tail+=round_up(z*z+w*w)
    return dict(grid=n,main=show(base*J/n),cross=show(cross0*J/n),terms_squared=show(tail*J/n),
                upper=show((base+cross0+tail)*J/n))

def run():
    params=read('feedback/params.json')
    prev=read('channel/account.json')['camera_KL_nats']
    return {s:dict(was=prev[s]['I_0_ss'][1],**proof(s,params[s])) for s in 'AB'}
if __name__=='__main__':
    print(json.dumps({k:suggest(k) for k in 'AB'} if '--propose' in sys.argv else run(),indent=2))
