"""A direction tails using only the certified 338 and 340 price numbers.
These two inputs must both be revalidated for true Gibbs samples.
No low-threshold input from the original 053 sample is imported.
"""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from functools import lru_cache
import csv
iv.dps=48
R=iv.mpf
here=Path(__file__).resolve().parent
repo=here.parents[1]
def read(file):
    with (repo/file).open() as fp:return [tuple(map(int,row)) for row in csv.reader(fp)]
table={i:(R(a)/10**32,R(b)/10**32) for i,a,b in read('research340/cost.csv')}
calls={i:R(a)/10**36 for i,a in read('research338/excess.csv')}
def x(i):return R(i)*64/100000
def gaussian(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def option(k,l,n=2048):
    sd=iv.sqrt(2*l)
    t=iv.exp(l+k)
    left=iv.log(t+iv.sqrt(t*t-1))
    assert 2*l<left and left<9
    dx=(9-left)/n
    total=R(0)
    for j in range(n):
        a=left+dx*j
        u=a+dx
        y=iv.log((iv.exp(u)+iv.exp(-u))/2)-l-k
        total+=dx*(y-1+iv.exp(-y))*(gaussian((a-2*l)/sd)+gaussian((a+2*l)/sd))/sd
    return total+2*sd*gaussian((9-2*l)/sd)*(1+2*l/(9-2*l))
def back(k,b,h,D):
    assert b<D and b in calls and D in calls
    def W(t):
        v=x(t-b)
        return iv.exp(k)*(iv.exp(v/h)-iv.exp(-v))
    total=table[D][1]
    grid=[t for t in calls if b<=t<=D]
    for i,j in zip(grid,grid[1:]):
        assert i<j
        total+=calls[i]*(W(j)-W(i))
    return total
def calc(u,b,h,l,D):
    k=R(u)-x(b)
    h=R(h)
    f=option(k,x(l))
    s=f+table[l][0]
    v=back(k,b,h,D)
    total=(1+h)*s+v
    print(u,b,h.b,l,D,f.b,s.b,v.b,total.b)
    return total.b
def price():
    a=calc('1.559972',400,'.1032',400,930)
    b=calc('3.041501',540,'.1756',540,4675)
    return (R('.6')*a+R('.4')*b).b
if __name__=='__main__':print('weighted direction tail',price())
