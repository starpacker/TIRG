"""Scale diagnostics only. First 2048 old static gauge inputs. No updates."""
import os,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent'))
import static_score as v
def pilot():
    rng=np.random.default_rng(np.random.SeedSequence([12907383292151729344310818827,0]))
    rows=[]
    for i in range(8):
        x=v.fourier(rng.standard_normal((256,123)))/np.sqrt(v.K+1.6)
        _,V,*_=v.st.action(x)
        weight=np.exp(.3*v.norm(x)-V)
        th=abs(v.theta(x))**2
        A=th[:,v.K==9].sum(1)
        B=th[:,v.K==18].sum(1)
        C=th[:,v.K==45].sum(1)
        q=A/3+B/6+C/12
        e,o=v.lensweak.density(x)[:,:,15].T
        rows.append(np.column_stack((weight,1+e,o,q,th.sum(1),A,B,C)))
    a=np.vstack(rows)
    w,e,o,q,g,A,B,C=a.T
    def avg(y):return np.average(y,weights=w)
    for x in [e,o,q,g,A,B,C]:
        print('mean, sd, max, w*max',avg(x),avg((x-avg(x))**2)**.5,max(abs(x)),max(abs(x)*w))
    for n in (2,4,6,8,10):
        print('degree, moments',n,*[avg(e**(n-k)*o**k) for k in range(0,n+1,2)])
        print('max row',*[max(w*e**(n-k)*o**k) for k in range(0,n+1,2)])
    for m in [q/1.e-4,(q/1.e-4-1)**2,(q/1.e-4-1.2)**2,(q/1.e-4-1.3)**2]:
        print('q units 1e-4, mean max w*max',avg(m),max(m),max(w*m))
    print('visible odd at j=0',avg(q*o**2))
if __name__=='__main__':pilot()
