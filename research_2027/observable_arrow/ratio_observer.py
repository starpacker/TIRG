"""Unknown-calibration complex ratio. Only public channels and unordered pairs."""
import sys
import numpy as np
from pooled import pooled_moments
from ring_observer import SPLITS,score


def ratio(records,h=2.7,sigma=.4):
    t,d,y,z=records.T
    if len(t)!=120000 or np.any(y>z) or np.any(abs(d)!=1):
        raise ValueError("expected sorted pairs in the original design")
    strata={}
    for j,(lo,hi) in enumerate(zip(SPLITS,SPLITS[1:])):
        if d[lo:hi].sum()!=0:
            raise ValueError("unbalanced channels")
        strata[j>=3,(j%3,)]=records[lo:hi][:,[0,2,3]]
    g,_=pooled_moments(strata,1,5,h,sigma)
    L,R=np.triu_indices(3)
    G=np.zeros((3,3))
    G[L,R]=G[R,L]=g
    try:
        if np.linalg.eigvalsh(G).min()<1.e-10:
            raise ValueError("singular Gram")
        theta=np.linalg.solve(G,[1,2,4*G[0,0]])
        m,c,u=theta
        J=theta@G@theta
        U0=.5*np.mean(y*y+z*z)-sigma*sigma
        def cross(k):
            a=slice(SPLITS[3+k],SPLITS[4+k])
            P,Q=y[a],z[a]
            weight=(2/np.sqrt(3)+2j*d[a])*P*Q
            v=weight*(1-t[a]/h)
            return weight.mean(),v.mean(),(v*(2/3)*(P*P+Q*Q-6*sigma*sigma)).mean()
        U,F,F3=cross(0)
        _,near,_=cross(1)
        V=h*((m+2*c)*F-2*c*near+u*F3)
        if abs(V)<1.e-10:
            raise ValueError("small denominator")
        lam=(U-U0)/V
        D=-lam.real
        if D<1.e-10:
            raise ValueError("bad D")
        s=2*J*lam.imag**2/D
        if not np.isfinite([s,D,lam.imag,abs(V),J,m,c,u]).all():
            raise ValueError("nonfinite solve")
        return [s,0 if (m>0 and c>=0 and u>=0) else 2,lam.imag,D,abs(V),J]
    except (ValueError,np.linalg.LinAlgError):
        return [0.,3,0.,0.,0.,0.]


if __name__=="__main__":
    size=120000*4*8
    while True:
        raw=sys.stdin.buffer.read(size)
        if not raw:
            break
        data=np.frombuffer(raw,np.float64).reshape(120000,4)
        values=list(score(data))+ratio(data)
        print(*(f"{v:.12g}" for v in values),flush=True)
