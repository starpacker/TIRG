"""Independent integer check of the binomial endpoints and fixed point likelihood costs."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import json
root=Path(__file__).resolve().parent
def read(p):return json.loads((root/p).read_bytes())
def risk(n,b):
    d=2*b.denominator
    p=b.denominator-b.numerator
    a=sum(comb(n,j)*p**j*(d-p)**(n-j) for j in range(n//2+1,n+1))
    return F(a,d**n)
def power(x,n):
    # 10^-45 directed grid for independent certification of probabilities.
    unit=10**45
    l=unit*x//1
    a=b=unit
    h=l+1
    def up(v):return -(-v//unit)
    while n:
        if n%2:a,b=a*l//unit,up(b*h)
        n//=2
        l,h=l*l//unit,up(h*h)
    return F(a,unit),F(b,unit)
def verify():
    table=read('restarts.json')
    ref=read('../joint/table.json')['camera_KL_nats']
    num=0
    for s in 'AB':
        for law,t in table[s].items():
            x,y=map(F,t['bias'])
            I=F(ref[s][law][1])
            h=t['joint_JS']
            if h:
                J=F(read('../../goal03r4_next/fifth_bounds.json')['joint']['channels'][s]['JS_upper'])
                a,b=map(F,(h['a'],h['b']))
                deficit=a*I/4+b*J
                assert x*x<=2*deficit-deficit**2<=y*y
                # Verify by exact real-root isolation on the shorter truncation.
                import sympy as sp
                z=sp.Symbol('z')
                poly=sp.Poly(sum((a+b/k-F(2*comb(2*k,k),4**k))/(4*k-2)*z**(k-1)
                                 for k in range(1,39)),z)
                assert poly(0)>0 and poly(1)>0 and not poly.intervals(inf=0,sup=1) and a>F(2*comb(78,39),4**39)
            else:
                def info(u):return sum(2*u**(2*k+2)/(2*k+1) for k in range(24))
                assert info(x)+2*x**50/(49*(1-x*x))<I<info(y)
            n=t['necessary']-1
            assert n%2 and risk(n,y)>=F(t['risk_lower'])>F(1,5)>risk(n+2,x)
            num+=1
            if t['sufficient_LLR'] is not None:
                m=F(t['mean_lower'])**2/F(t['second_upper'])
                n=t['sufficient_LLR']
                N=t['sufficient_score']
                assert n%2 and m*n<=1-m
                assert power(1-m,n)[1]<=F(2,5)<power(1-m,n-2)[0]
                assert power(1-m,N)[1]<=F(4,25)<power(1-m,N-1)[0]
    print('Checked',num,'restart lower endpoints, two global majorants and three pairs of sufficient counts.')
if __name__=='__main__':
    assert __debug__
    verify()
