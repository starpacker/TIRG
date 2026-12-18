"""Positive-part action transform and propagation of the posterior martingale."""
from fractions import Fraction as F
from moments import checks,rr,iv,R,shift,tau
from scan_moment import frozen,here,n,blocks,scale
import csv
def flow(m,G,debug=False):
    # Same non-trigger additions as gate_lift/martingale.
    assert 0<m<R('.001') and G>0
    W=R('.000445')**2+R('.000198')**2
    r=iv.sqrt(W)
    LD=R('2.055')
    gg=R('.628');eps=R('.1')
    X=[R(1),R(0),R(0)]
    Y=[R(0),R(1),R(0)]
    o=[R(0),R(0),R(1)]
    heat=[R(0)]*3
    B=C=fee=R(0)
    b=R('.0018')
    a=rr(tau)
    for k in range(27,43):
        for i in range(3):
            Q=a*X[i]+b*Y[i]+G*o[i]/(4*b)
            heat[i]+=Q+W*o[i]
            Y[i]+=12*(Q+LD/2*W*o[i])
            X[i]+=LD*m*o[i]
        u=shift(k)
        b0=R('3.37')*u**4/16000
        B+=b0
        C+=2*iv.sqrt(r*R('4.26')/16000)*u**2
        v=R('.53')*(iv.sqrt(2*r)+R('.00115'))**4+2*b0
        for i,(d,H) in enumerate([(3*gg-1,2-2*gg),(2*gg,1-gg)]):
            extra=(R(4)/3*r+H*iv.sqrt(v))**2
            if i==0:extra+=4*(2-gg)*W+H**2*2*b0/eps
            fee+=extra/(8*d)
    p=R('.12')
    cross=[C*(v/p+p*j)/2 for v,j in zip(X,o)]
    gate=R('.000194076044')
    A=[v+w+j*(B+fee+gate) for v,w,j in zip(heat,cross,o)]
    if debug:
        print('heat, cross',*[x.b for x in heat+cross])
        print('B, fee, gate',B.b,fee.b,gate.b)
        print('initial D and D^2, dynamic',*[x.b for x in A])
    assert A[0]<R('.007') and A[1]<R('.034')
    return A[2].b
def estimate():
    assert __debug__
    v,w=checks()
    assert blocks==512 and n==16384
    def guard(x):return iv.sqrt(27*x/(n*blocks))
    return guard(v),guard(w)
def diagnostic():
    dm,dg=estimate()
    print('pre-scan guards',dm.b,dg.b)
    for raw in ('.000418','.000440'):
        for y in ('1.9e-8','2.4e-8','3e-8','4e-8','4.8e-8'):
            print('illustrative',raw,y,flow(R(raw)+dm,R(y)+dg))
def evaluate():
    frozen()
    dm,dg=estimate()
    with (here/'prices.csv').open() as fp:
        rows=list(csv.reader(fp))
    assert [int(r[0]) for r in rows]==list(range(blocks))
    assert all(len(r)==9 and float(r[3])>1e-12 and float(r[4])<1e-10 for r in rows)
    assert all(len(set(r[i] for r in rows))==blocks for i in (1,2))
    import numpy as np
    with np.load(here.parent/'gibbs_fix/fields_512.npz') as old:
        assert old['sha'].tolist()==[r[2] for r in rows]
    raw=sum(int(r[6]) for r in rows)
    squares=sum(int(r[7]) for r in rows)
    pos=sum(int(r[8]) for r in rows)
    assert 0<pos<squares
    m=R(raw)/(scale*n*blocks)
    G=R(pos)/(scale**2*n*blocks)
    print('raw summaries',raw,squares,pos)
    print('diagnostic second moment',(R(squares)/(scale**2*n*blocks)).b)
    print('observed, statistical guard, upper mean',m.b,dm.b,(m+dm).b)
    print('observed, statistical guard, upper Gamma',G.b,dg.b,(G+dg).b)
    return flow((m+dm).b,(G+dg).b,True)
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['pilot']:diagnostic()
    else:print('dynamic',evaluate())
