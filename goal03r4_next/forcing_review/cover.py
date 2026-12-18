"""Independent fixed-point envelopes over the radial norm and zero-free cubic amplitude."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, factorial
import sys
sys.path.insert(1,str(Path(__file__).resolve().parents[1]/'affine_review'))
from envelope import contractions
from receipt import caps,fees,cols
u=10**30
def up(t):return -((-t.numerator*u)//t.denominator)
def ceil(x,y):return -((-x)//y)
def mul(a,b):return ceil(a*b,u)
def expup(x):
    y=up(1/(1-x/2**16))
    for _ in range(16):y=mul(y,y)
    return y
def cells():
    c,a=F('.03133'),F('.008755')
    assert 4*c**3<27*(c-a)*F('.0143')**2
    assert F(36,40)+F('.3')-F(40,12)<0
    assert expup(F('.54'))<up(F('1.717'))
    assert F('1.717')*F('.55')/96<caps[9]
    assert F('1.717')*(F('.55')/96-F('.0001'))**2<caps[10]
    for j in range(1,401):
        T=F(j,10)
        top=min(max(F('3.6'),T-F('.1')),T)
        w=expup(F('.3')*top-top*top/24)
        b=up(F('1.007')+F('.00436')*T)
        y=isqrt(up(T)*u)+1
        y=mul(y,up(F('.16801')+F('.0143')*T))
        yield w,b,y
def run():
    # Independent Wick sums by counts of outstanding legs.
    m16,m24=[F(contractions((0,0,d),118),1000**d*6**(d//2))*F('.004833')**(d//2) for d in (16,24)]
    print('16th 24th prices',float(m16),float(m24))
    support=list(cells())
    hi=list(map(up,caps[:9]))
    rates=[F(0)]*9
    arg=[0]*9
    # Half the original step in H. No tuned input or screening.
    for j in range(100,801):
        x=up(F(j,200))
        row=[0]*9
        for w,b,y in support:
            v=x+y
            s=mul(v,v)
            e=b+ceil(s,2)+ceil(mul(s,s),24)
            o=v+ceil(mul(v,s),6)
            E=mul(e,e);O=mul(o,o)
            a=mul(E,E);d=mul(O,O)
            line=[E,O,a,mul(E,O),d,mul(a,E),mul(a,O),mul(d,E),mul(d,O)]
            for k,z in enumerate(line):
                if w*z>row[k]:row[k]=w*z
        for k,z in enumerate(row):
            val=F(z,u*u)
            if j==100:assert val<caps[k]
            r=(val-caps[k])*m16/F(j-1,200)**16
            if r>rates[k]:rates[k],arg[k]=r,j
    print('column inner-bin right edge, near fee, outer fee, total, frozen fee')
    for k,val in enumerate(rates):
        far=F(row[k],u*u)*m24/4**24
        assert val+far<fees[k],(k,float(val+far),float(fees[k]))
        print(cols[k],arg[k]/200,*['%.11g'%float(v) for v in [val,far,val+far,fees[k]]])
if __name__=='__main__':
    assert __debug__
    run()
