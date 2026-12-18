"""Analytic interpolation proposal. Uses static fourth order and Wick inputs."""
import os,sys,math
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent'))
from wick import make
from mpmath import iv
iv.dps=40
R=iv.mpf
@lru_cache(None)
def even(j):
    assert j%2==0
    if not j:return R(1)
    return (j-1)*even(j-2)/R('1.6')
@lru_cache(None)
def cube(j):
    if not j:return R(1)
    f=make(118)(j)
    return R(f.numerator)/f.denominator*R('.004833')**(j//2)
def plus(x,y):
    return [a+b for a,b in zip(x,y)]
@lru_cache(None)
def peak(a,b):
    # Max (1.0063+.00436 S)^a (.16801+.03133 S)^b exp(.3 S-S²/24)
    lo,hi=F(0),F(40)
    for _ in range(36):
        s=(lo+hi)/2
        q=F('.3')-s/12+a*F('.00436')/(F('1.0063')+F('.00436')*s)+b*F('.03133')/(F('.16801')+F('.03133')*s)
        if q>0:lo=s
        else:hi=s
    z=R([R(lo.numerator)/lo.denominator,R(hi.numerator)/hi.denominator])
    return (R('1.0063')+R('.00436')*z)**a*(R('.16801')+R('.03133')*z)**b*iv.exp(R('.3')*z-z*z/24)
@lru_cache(None)
def scalar(a,b):
    assert b%2==0
    return sum(peak(a,b-j)*math.comb(b,j)*cube(j)*even(b-j) for j in range(0,b+1,2))/R('.62632568')
def high(n,k):
    p={(0,0):F(1)}
    for j in range(n):
        q={}
        for (m,l),f in p.items():
            for a,b,r in ([(0,1,1),(0,3,6)] if j<k else [(1,0,1),(0,2,2),(0,4,24)]):
                t=m+a,l+b
                q[t]=q.get(t,0)+f/r
        p=q
    return sum(R(f.numerator)/f.denominator*scalar(m,l) for (m,l),f in p.items())
if __name__=='__main__':
    for n in [6,8]:
        print(n,[float(high(n,k).b) for k in range(0,n+1,2)])
