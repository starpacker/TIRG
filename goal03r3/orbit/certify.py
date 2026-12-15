"""Frozen sign-entropy reduction. Static summaries plus deterministic bounds."""
import sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import numpy as np
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parents[1]/'goal03r18'))
from clock import R,iv,mills,quantile,probability,transfer

def guards():
    # U=t^4/24.  t>=||x||.  Bound both static importance clipping and
    # the maximum observation used in the one-sided product test.
    assert R('.187')**2*36**2>45
    assert R('3.31')**2>R('.02')**2*81*337
    assert iv.exp(R('.54'))<R('1.72') and iv.log(1/R('.0003'))<R('8.12')
    assert 12*iv.log(2)+15<24
    norm=sum(1/(R('1.6')+9*(i*i+j*j+k*k)) for i in range(-3,4) for j in range(-3,4)
             for k in range(-3,4) if i*i+j*j+k*k<=9)
    assert iv.exp(R('.3')*norm-norm**2/8)>R('.54')
    # directed right/left bounds on 0<t<6
    top=R(0)
    for j in range(1200):
        t=R(j+1)/200
        a=R(j)/200
        lw=R('.3')*t*t-a**4/24
        var=R('.0005')*(R('.187')*t**6-R('.2')*a**4+R('.36')*t*t)
        assert var>0
        assert iv.log(R('3.2'))-lw > R(6)*iv.sqrt(var)+var/2
        # Drop the negative cross term in the passive drift norm.
        e=R('.00025')*((R('3.31')*t*t+2)**2+(iv.sqrt(R('.187')*t**6+R('2.79')*t*t)+2)**2)
        value=iv.exp(lw)*16*(e+130*(e+R('.00055'))**2+460*e*e)
        top=max(top,value)
    assert top<800
    # t>=6 implies e<=t^6, and t^12 w decreases.
    assert iv.exp(R('.3')*36-R(6)**4/24)*16*1000*6**12<1
    cap=R('1.72')*600+800+16*R('3.2')*18*R('8.12')
    assert cap<10000
    assert 16*18*R('8.12')*R('1.72')*mills(R(6),16)/R('.54')<R('.000008')
    print('proposal, total statistic guards',top.b,cap.b)


def excess():
    # E(U-18)+ via a stopped call and disjoint positive martingale increments.
    times=[39,46,59,76,97,122,150,180,210,240,270,300]
    z=[quantile(probability(F(j,100))) for j in times[:-1]]
    ret=R(0)
    for n in range(49,65):
        l=R(39*n)/6400
        v=iv.sqrt(2*l)
        c=18*iv.exp(l)
        x=iv.log(c+iv.sqrt(c*c-1))/v
        call=mills(x-v,18)+mills(x+v,18)-36*mills(x,17)
        for a,b,t in zip(times,times[1:],z):
            da=R(a*n)/6400
            dt=R((b-a)*n)/6400
            call+=mills(t-iv.sqrt(2*da),18)*iv.sqrt(dt/iv.pi)
        ret+=call
    print('sum of capped call bounds',ret.b)
    return ret


def summary():
    for row in (home/'freeze.sha256').read_text('ascii').splitlines():
        sha,name=row.split()
        assert hashlib.sha256((home/name).read_bytes()).hexdigest()==sha
    with np.load(home/'pairs.npz') as raw:
        v=raw['lo']
        assert v.shape==(2048,2) and v.dtype==np.int64
        A,B=[sum(map(int,i)) for i in v.T]
        print('diagnostics',raw['stats'].mean(0))
    assert A<8*2**48<B
    theta=R(8*2**48-A)/(B-A)
    print('test endpoints, certified static ratio', A,B,theta.b)
    return theta


def price(recheck=False):
    guards()
    if recheck:
        for n in [48,64]:
            j,u,v,hit=next(transfer(n))
            assert j==3000
            if n==48:
                assert u<R('.197') and hit<R('2.54e-11')
            else:
                assert u<R('.306') and v<R('.545') and hit<R('2.19e-10')
    # Full L48 with stop 2.25 and tail allowance after 3.
    pre=48*(R('.001771')+R('.197')*iv.sqrt(R('2.413e-7')))+R('3e-9')
    shift=R('.197')**2/4
    prop=16*(R('.306')**2/(4*130)+R('.545')**2/(4*460))
    gate=16*R('.306')**2/(4*190)+R('8.12')*excess()
    err=17*(2*iv.exp(-15)+50*R('2.19e-10'))+R('.000008')
    static=summary()
    total=pre+shift+prop+gate+err+static
    print('pre, initial, proposal, gate, errors',*[x.b for x in [pre,shift,prop,gate,err]])
    print('all12, one JS upper',total.b,(total/12).b)
    return total/12


if __name__=='__main__':
    price('--full' in sys.argv)
