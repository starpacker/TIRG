"""Positive polynomial tail by cells in the radial norm T and pure cubic H."""
import sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent'))
from wick import make
from mpmath import iv
iv.dps=43
R=iv.mpf
names=['e2','o2','e4','e2o2','o4','e6','e4o2','e2o4','o6','q','s']
caps=['8','6','45','36','30','700','500','400','350','.010','.000056']
def proof():
    # max c*t+(a-c)*t^3 over [0,1]
    c=R('.03133')
    assert 2*c/3*iv.sqrt(c/(3*(c-R('.008755'))))<R('.0143')
    M=make(118)
    upper=[]
    for j in [16,24]:
        v=M(j)
        upper.append(R(v.numerator)/v.denominator*R('.004833')**(j//2))
    print('moments',upper)
    # T>=40 included by highest radial growth exponent 36 on each term
    assert R(36)/40+R('.3')-R(40)/12<0
    rates=[R(0)]*9
    at=[0]*9
    def cell(i):
        T=R(i)/10
        y=iv.sqrt(T)*(R('.16801')+R('.0143')*T)
        t=min(max(R('3.6'),T-R('.1')),T)
        W=iv.exp(R('.3')*t-t*t/24)
        return y.b,(R('1.007')+R('.00436')*T).b,W.b
    # For a bin of H take the largest upper endpoint over all radial cells.
    T=[cell(i) for i in range(1,401)]
    def row(t,H):
        y,b,w=t
        u=H+y
        a=(b+u*u/2+u**4/24)**2
        d=(u+u**3/6)**2
        return [q*w for q in [a,d,a*a,a*d,d*d,a**3,a*a*d,a*d*d,d**3]]
    # Per-bin maximum over T, positive coefficients. On [4,infty) P(H)/H^n decreases.
    # Use n=16 on [0,4], switch to the 24th moment only in the far tail.
    for j in range(50,401):
        U=R(j)/100
        den=[((U-R('.01'))**(-n))*upper[i] for i,n in enumerate([16,24])]
        box=[R(0)]*9
        for t in T:
            box=[max(x,y.b) for x,y in zip(box,row(t,U))]
        for i,hi in enumerate(box):
            if j==50:assert hi<R(caps[i])
            rate=((hi-R(caps[i]))*den[0]).b
            if j==400:
                rates[i]+= (hi*upper[1]/U**24).b
                rate+=(hi*upper[1]/U**24).b
            if rate>rates[i]:rates[i],at[i]=rate,j
    assert iv.exp(R('.54'))<R('1.717')
    assert R('1.717')*R('.55')/96 < R(caps[-2])
    assert R('1.717')*(R('.55')/96-R('.0001'))**2<R(caps[-1])
    for i,rate in enumerate(rates):print(names[i],at[i],rate)
if __name__=='__main__':
    assert __debug__
    proof()
