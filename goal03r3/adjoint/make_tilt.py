"""Recompute the outward table of conditional harmonic derivative bounds."""
import tiltball as b
from mpmath import iv
from math import lcm
from itertools import product
from collections import Counter
import sys
iv.dps=40
R=iv.mpf
def constants():
    # Integer convolutions on Z^3, no wrap.
    den=lcm(*map(int,b.Q))
    p={tuple(x):den//int(q) for x,q in zip(b.wave,b.Q)}
    assert sum(p.values())*1000**2<1883**2*den
    y=Counter()
    for x,q in zip(b.wave,b.q2):
        # 1e-7 upward on each Q2
        from fractions import Fraction as F
        exact=(9*int(x@x)+F('2.67010586735269'))**2/4000
        u=int(q*1e7)+2
        assert exact*10**7<u<17510000
        x=tuple(x)
        for z,w in p.items():y[tuple(i+j for i,j in zip(x,z))]+=w*u*u
    assert max(y.values())*10**6<1598**2*den*10**14
    for n in (3,4):
        s=p
        for _ in range(n-1):
            y=Counter()
            for x,v in s.items():
                for z,w in p.items():y[tuple(i+j for i,j in zip(x,z))]+=v*w
            s=y
        assert max(y.values())*1000**(2 if n==3 else 4)<(697**2 if n==3 else 995**4)*den**n
    print('convolution constants pass',flush=True)
def build():
    hist=Counter(map(int,b.K))
    q={k:(R(k)+R('2.67010586735269'))**2/4000 for k in hist}
    out=[[R(0)]*513 for _ in range(4)]
    for j in range(1,73):
        u=2*iv.pi*j/5
        F=iv.sin(u)/u+(iv.cos(u)-u*iv.sin(u)-iv.exp(-R('1.5'))*((-1)**j))/(1+u*u)
        w=abs(F)*R('.8')
        for k,n in hist.items():w*=(1+(R('.004')*u*q[k])**2)**(-R(n)/4)
        rate=R('.004')*u*u/(1+(R('.004')*u*q[81])**2)
        fall=iv.exp(-rate/64)
        vec=(w,u*w,u*u*w,u**4*w)
        for i,v in enumerate(vec):
            for l in range(513):
                out[i][l]+=v
                v*=fall
    table=b.np.empty((4,513))
    for i,row in enumerate(out):
        for j,v in enumerate(row):
            s=b.np.nextafter(float(v.b),b.np.inf)
            assert R(float(s))>v
            table[i,j]=s
    print('columns 0,1,2,4',table[:,[0,64,128,256]],flush=True)
    return table
if __name__=='__main__':
    constants()
    table=build()
    if '--save' in sys.argv:b.np.save(b.here/'attenuate.npy',table)
    else:assert b.np.array_equal(table,b.table())
