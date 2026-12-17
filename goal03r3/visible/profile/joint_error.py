"""Quadratic storage for the shared 48th and 48..63 time-average errors."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import numpy as np
import sys
here=Path(__file__).resolve().parent
weak=here.parents[1]/'weakdual'
sys.path.insert(0,str(weak/'spectrum'))
from thermal import iv,cap,layer,sq,R,rr
from local_fit import profile as coeffs

@lru_cache(None)
def losses(verbose=True):
    # z>=1/4 is needed by the first-frame tangent, v>=0 by transition positivity.
    sys.path.insert(0,str(weak))
    from trialprice import coefficients
    count,K,q,link,key,rows=coefficients()
    A,W,D=rows[48]
    z=A**2/q[0,0,0]+sum(6*n*W[key(i,j,k)]**2/(q[i]*q[j]*q[k]) for (i,j,k),n in link.items())
    assert 0<z<R('.03138')
    # F(u,z) >= f(u). Global minimum by a square around -1.6.
    x=R('-1.6')
    u=1-R('.03138')/2
    f=u*(1+x+x*x/2)+x**3/6+x**4/24
    df=u*(1+x)+x*x/2+x**3/6
    curvature=(u+x+x*x/2)/2-(1+x)**2/6
    f0=f-df**2/(4*curvature)
    assert curvature>0 and f0>R('.258')
    # E exp(-s*d) via the Gaussian Laplace order of centered linear forms.
    s=R(560)
    log=sum(n*(s*D[k]/q[k]-iv.log(1+2*s*D[k]/(1+K[k]))/2) for k,n in count.items())
    assert all(D[k]<0 and 1+2*s*D[k]/(1+K[k])>0 for k in count)
    low=(2/s)*iv.exp((log-s*(f0-R('.25')))/2-1)
    def upper(y):
        return R(4)**4/5**5*R('2.559')**5/y**4
    # max (x-y)+ /x^5 is 4^4/(5^5 y^4)
    l=sq(low**2+upper(R(12))**2).b
    m=upper(R(9)).b
    if verbose:print('first polynomial inf, first low RMS, both clipping RMS, average high RMS',*[v for v in (f0.a,low.b,l,m)],flush=True)
    return l,m

def energy(even,odd):
    # Units are absolute RMS. The whole 64-step event is used only once.
    return (8*(rr(F(even))+R('.000005126')))**2+(8*(rr(F(odd))+R('.000006847')))**2

def fast(E,P,Q,c,d):
    # Float64 candidates ONLY. Freeze positive split points and gains for replay.
    a,b,grid=coeffs('.9',63)
    k=np.full(62,len(a)-1)
    r=np.full(63,np.sqrt(E/63))
    for _ in range(50):
        x=np.zeros(64)
        y=np.zeros(63)
        for i in range(63):
            if i:
                vals=a*x[i]**2+b[i-1]
                k[i-1]=np.argmin(vals)
                y[i]=np.sqrt(vals[k[i-1]])
            x[i+1]=y[i]+r[i]
        u=x[48]+c
        v=x[48:].mean()+d
        g=np.zeros(64)
        g[48]=P*u
        g[48:]+=Q*v/16
        for i in range(62,0,-1):g[i]+=g[i+1]*a[k[i-1]]*x[i]/y[i]
        r=g[1:]*np.sqrt(E)/np.linalg.norm(g[1:])
    beta=np.max(g[1:]/r)
    return x,grid[k],beta*1.00001,P*u*u+Q*v*v

def storage(even,odd,extra='0',verbose=True):
    iv.dps=44
    E=energy(even,odd)
    P=2+1/(4*R('.13'))
    Q=4/R('1.7')+rr(F(extra))
    c,d=losses(verbose)
    x,ks,beta,_=fast(*[float(v.b) for v in (E,P,Q,c,d)])
    y=[R(float(t)) for t in x]
    h=y[48]+c
    u=sum(y[48:])/16+d
    weights=[R(0)]*48+[Q*u/(16*z) for z in y[48:]]
    weights[48]+=P*h/y[48]
    constant=P*h*c+Q*u*d
    beta=R(float(beta))
    value=beta*E+constant
    B=weights[-1]
    for i in range(62,0,-1):
        assert 0<B<beta
        k=int(ks[i-1])
        assert 40<=k<=90
        t=beta*B/(beta-B)
        value+=t*layer(i,k)
        B=weights[i]+cap(k)*t
    assert 0<B<beta
    if verbose:
        print('thresholds',*map(int,ks))
        print('energy, gain, last margin, combined loss',E.b,beta,(beta-B).a,value.b,flush=True)
    return value.b
if __name__=='__main__':
    assert len(sys.argv) in (3,4)
    print('sensitivity for external inputs only')
    storage(*sys.argv[1:])
