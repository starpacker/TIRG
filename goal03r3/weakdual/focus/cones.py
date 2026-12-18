"""Nested analytic excess events. No field samples."""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from functools import lru_cache
import sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here),str(here.parent/'excess')]
from halo import shell_bound
from chaos import price
from enclosure import rr,R
cuts=[('.38','1.375','6.1',2900),('.43','1.405','6.4',3500),
      ('.49','1.445','6.8',4100),('.60','1.5','7.5',5100)]
def failure(sigma,d,t):
    k=iv.sqrt(iv.sqrt(R(45)))
    b=iv.sqrt(R('.0005'))*(R('7.5')+k*R('3.3')**3/6)
    p=iv.exp(6*b*b)*(R('.06754')/sigma)**(R(144)/13)
    u=R('46.6')*d*d/2
    H=sum(u**j/iv.factorial(j) for j in range(12))*iv.exp(-u)
    return (p+H+iv.exp(-t*t/2)).b
def cover(sigma,d,t,budget):
    h=d*d
    k=iv.sqrt(iv.sqrt(R(45)))
    l=iv.sqrt(iv.sqrt(R('4.76')))
    j=iv.sqrt(R('3.76'))
    beta=R('.999935')
    assert iv.log(10)<R('2.31') and -iv.log(1-beta)<R('9.65')
    assert iv.exp(R('.54'))<R('1.72') and R('1.1')*R('1.0001')**122<R('1.114')
    assert iv.log(48)<R('3.88') and 6+iv.log(4)<R('7.4') and 24+iv.log(12)<R('26.5')
    var=R('.002')*(122*R('1.0001')**2+R('1.1')**2)
    G=R('9.65')
    def total(w,initial,e,g):
        r=R('1.114')
        return (8*R('1.72')+w*(initial+16*(9*(e+r*g)+R('3.4')*(e**2+r*(2*e+g)*g)))).b
    assert 12+R('.6')*25-625/R(6)<0
    assert total(iv.exp(R('7.5')-R(625)/24),400,(R('7.94')*125+15)**2/4000,G)<budget
    def cell(y0,y1,q0,q1,body):
        y=rr(y1)
        r=rr(q1)*y
        w=iv.exp(R('.3')*r**2-rr(y0)**4/24)
        u=y*y*iv.sqrt(1-rr(q0)**4)
        X=r*r+j*u
        z=min((45*r**4).b,((y+l*d)**4).b,
            (y**4+(2*r*r+6*j*u)*h+R('.76')*h*h+4*(u+j*h)*d*iv.sqrt(X)).b)
        V=z+min((12*r*r*h).b,(3*r**4).b)+R('4.76')*h*h
        C=k*y**3/6
        A=iv.sqrt((k*z**(R(3)/4)/6+min((h*r).b,(2*r**3/(3*iv.sqrt(3))).b))**2+(r*r*d)**2)
        e=(C+A+15)**2/4000
        L=min(R('26.5').b,(R('3.88')+max(R(0),(V-rr(y0)**4).b)/24).b)
        initial=12*(L-1)+R('.125')+R('.13')*max(L,R('7.4').b)**2
        if not body:return total(w,initial,e,G)
        m=y*(R('.999')+k*R('.082')**2/2)+k*R('.001')*(R('7.5')+C)
        Y=(m**4+6*var*m*m+3*var**2)**(R(1)/4)+t*iv.sqrt(R('.002'))*R('1.1')*k
        D=sigma+(A**2+(k*Y**3/6)**2)/4000
        p=beta*iv.exp(-D)
        g=max(R('2.31').b,(-D*p+(1-p)*iv.log((1-p)/(1-beta))).b)
        return total(w,initial,e,g)
    box=[(F(0),F('3.3'),F(0),F(1),True),(F('3.3'),F(5),F(0),F(1),False)]
    accepted=0
    largest=R(0)
    while box:
        y0,y1,q0,q1,body=box.pop()
        value=cell(y0,y1,q0,q1,body)
        if value<budget:
            accepted+=1
            largest=max(largest,value)
            continue
        assert max(y1-y0,q1-q0)>F(1,20000),(value,y0,y1,q0,q1)
        if y1-y0>4*(q1-q0):
            ym=(y1+y0)/2
            box.extend(((y0,ym,q0,q1,body),(ym,y1,q0,q1,body)))
        else:
            qm=(q1+q0)/2
            box.extend(((y0,y1,q0,qm,body),(y0,y1,qm,q1,body)))
    p=failure(sigma,d,t)
    print('cap, boxes, largest, failure',budget,accepted,float(largest),float(p))
    return p
@lru_cache(None)
def charge():
    iv.dps=40
    assert shell_bound()
    assert price()<F('.06754')**12
    bounds=[z[-1] for z in cuts]+[23200]
    assert bounds[0]==2900 and all(i<j for i,j in zip(bounds,bounds[1:]))
    return sum((high-low)*cover(*map(R,row[:3]),low)
                for row,low,high in zip(cuts,bounds,bounds[1:])).b
if __name__=='__main__':print('excess',charge())
