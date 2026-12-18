"""An ordered product of two static tests on different time windows, with a common tail."""
from pathlib import Path
from fractions import Fraction as F
import sys
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'timeblock'),str(root/'perimeter')]
import window,static
import certificate,center,receipt
from mpmath import iv
sys.path.insert(0,str(root))
sys.path.insert(0,str(root/'perimeter'))
from perimeter import local
assert Path(local.__file__).resolve()==root/'perimeter/local.py'
def whole():
    a=center.bounds()
    b=static.receipt()
    assert 2*center.MCORE==static.n*static.blocks==2**23
    assert center.scale==static.scale==2**46 and center.rho==F('.98')
    assert center.Ltest==9 and center.seed_main!=static.seed
    assert 4*iv.exp(-9)<iv.mpf('.00049364')
    c={}
    for t in (F(0),F(1)):
        avg=(1+2*t)/3
        c[avg]=[]
        for q in (0,1):
            new=(a[q]+2*b[t][q]-F('9.5')*center.Cexact[q]/(center.MCORE*center.rho))/3
            with np.load(root/'weakdual/main.npz') as prev,np.load(root/'timeblock/forms.npz') as last:
                log=sum(map(int,prev['lo'][:,q]))+sum(map(int,last['logs'][:,q,int(2*t)]))
            exact=(9-F(log,center.scale))*center.Cexact[q]/(3*center.MCORE*center.rho)
            assert new==exact
            c[avg].append(new)
            print('time, parity, combined log, main upper',avg,q,log,float(new))
    for q in (0,1):b[F(1)][q]=min(b[F(1)][q],a[q])
    return b,c
def gather(tail,pooled=True):
    raw,c=whole()
    output={}
    for q,k in enumerate(('odd','even')):
        rows={t:v[q] for t,v in raw.items()}
        if pooled:
            for t,v in c.items():rows[t]=min(rows.get(t,v[q]),v[q])
        for t in window.ticks:
            cand=[a for u,a in rows.items() if u>=t]
            for u,a in rows.items():
                for z,b in rows.items():
                    if u<t<z:cand.append(((z-t)*a+(t-u)*b)/(z-u))
            m=min(cand)
            result=certificate.root_upper(max(F(0),m)+tail[q])
            print('RMS',pooled,t,k,float(m),float(result))
            output[k+str(int(t*8))]=result
    return output
def collect():
    assert __debug__
    receipt.risk()
    tail=local.tails()
    for i,a in enumerate(tail):print('price local tail',i,float(a))
    old=gather(tail,False)
    out=gather(tail)
    assert all(out[k]<=old[k] for k in old)
    assert not any(k in sys.modules for k in ('law','calendar_bound','project'))
    return out
if __name__=='__main__':
    if sys.argv[1:]==['--test']:whole()
    else:print(collect())
