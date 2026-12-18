"""Variational martingale gate calculation, deterministic after gate_lift.
Use archived c=.24 and the already verified simultaneous product event.
"""
from mpmath import iv
from fractions import Fraction as F
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import restored
R=iv.mpf
def check():
    # Fractional identities d^2/dw^2 with diffusion coefficient 1-w^2.
    # Check L D <= 2.055 and L D^2 <= 12 D using Bernstein subdivision.
    sys.path.insert(0,str(here.parents[1]/'start_fix'))
    from posterior import check_pos,bernstein
    from math import comb
    def diff(scale,a):
        c=[scale*F('-.4')**i*comb(3,i) for i in range(4)]
        return [x-y for x,y in zip(c,(1,a-2,1-2*a,a))]
    assert check_pos(bernstein(diff(F('2.055')/2,F('1.2')),3),10)
    assert check_pos(bernstein(diff(F(1),F('.4')),3),10)
    # If z=(u^2+u-gamma)_+ then u^2+1.1 z^2/(4 d) <= D(u).
    g=F('.628')
    assert 2*g>F(9,8)
    for j in range(1000):
        a=F(j,1000);b=F(j+1,1000)
        z=max(0,b*b+b-g)
        d=2*g-max(0,1+b-2*g)/2
        assert F('1.1')*z*z*(1-F('.4')*a*a)<=F('1.6')*d*a**4
    assert g*F('.24')>=F('.15')
    a=z=R(0)
    for j in range(43):
        a=R('.00228')+R('.99732')*a
        if j>=27:z+=a/R('.146')/16
    z=R('.213')+R('.787')*z
    L=R('1.37')
    for r,w in [(R(31)/32,z**(R(31)/32)),(R(4)/5,2*iv.exp(R('.001')*R('15.168')**2)*(z*R('.2399'))**R('.8'))]:
        ratio=L*w*(1+(2*L)**(-r))/8
        assert ratio<R('.628')*R('.24')
        print('trigger threshold',ratio.b)
    assert R('.0005')*R('15.168')**2<R('.116')
    assert iv.sqrt(R('.0005'))*R('.146')**2*R('4.79')/2<R('.00115')
    assert (iv.exp(R('.116'))-1-R('.116'))/R('.116')**2<R('.53')
def costs():
    import csv
    price=restored.load()
    with (here.parent/'products.csv').open() as f:
        data=[tuple(map(int,row)) for row in csv.reader(f)]
    assert [u[0] for u in data]==list(range(96))
    v,w=[sum(row[i] for row in data) for i in (5,6)]
    assert (v,w)==(-63457366672296,-63834946207274)
    product=(iv.exp(R(v)/10**13)+iv.exp(R(w)/10**13))/2
    m=1-iv.exp((iv.log(product)-11)/393216)
    q,t=price['correction']()
    result=R('.24')*(q*m+t)
    print('c=.24, verified upper',result.b)
    assert result<R('.000033777455')
def flow():
    iv.dps=48
    check()
    costs()
    g=R('.628')
    eps=R('.1')
    m,s=R('.000445'),R('.000198')
    W=m*m+s*s
    r=iv.sqrt(W)
    LD=R('2.055')
    X=[R(1),R(0),R(0)]
    Y=[R(0),R(1),R(0)]
    o=[R(0),R(0),R(1)]
    heat=[R(0)]*3
    xs,ys=R('.0162'),R('.00215')
    def at(v):return v[0]*xs+v[1]*ys+v[2]
    B=C=fee=R(0)
    for k in range(27,43):
        q=iv.sqrt(at(Y)-at(X)**2)
        L=at(X)/q
        assert m-s*L>0
        for i in range(3):
            Q=(m-s*L)*X[i]+s*Y[i]/(2*q)+s*(1+L*L)*q*o[i]/2
            heat[i]+=Q+W*o[i]
            Y[i]+=12*(Q+LD/2*W*o[i])
            X[i]+=LD*m*o[i]
        a=R('2.28')/R('2.68')*(1-R('.99732')**k)
        b0=R('3.37')*a**4/16000
        B+=b0
        C+=2*iv.sqrt(r*R('4.26')/16000)*a**2
        u=R('.53')*(iv.sqrt(2*r)+R('.00115'))**4+2*b0
        for i,(d,H) in enumerate([(3*g-1,2-2*g),(2*g,1-g)]):
            extra=(R(4)/3*r+H*iv.sqrt(u))**2
            if i==0:extra+=4*(2-g)*W+H**2*2*b0/eps
            fee+=extra/(8*d)
    p=iv.sqrt(at(X))
    cross=[C*(v/p+p*j)/2 for v,j in zip(X,o)]
    trigger=16*(g*R('.000033777455')+R('.000001276973'))
    U=[v+w+j*(B+fee+trigger) for v,w,j in zip(heat,cross,o)]
    print('heat and cross',*[x.b for x in heat+cross])
    print('B, extra gate, static gate',B.b,fee.b,trigger.b)
    print('total beta, zeta, constant',*[x.b for x in U])
    assert U[0]<R('.007') and U[1]<R('.034') and U[2]<R('.000544970')
    return U[2].b
if __name__=='__main__':flow()
