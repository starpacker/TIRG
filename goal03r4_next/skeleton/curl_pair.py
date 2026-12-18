"""Exact rational local midpoint circulation, cosine subspace of the 123 real modes."""
from fractions import Fraction as F
from mpmath import iv
iv.dps=45
g=F(1,50)
h=F(1,1000)
def r(x):return iv.mpf(x.numerator)/x.denominator
def cosine(a,c=F(0)):return {1:a/2,-1:a/2,2:c/2,-2:c/2}
def prod(x,y,gradient=False):
    a={}
    for i,p in x.items():
        for j,q in y.items():
            a[i+j]=a.get(i+j,0)+p*q*(-9*i*j if gradient else 1)
    return a
def add(x,y,t=1):return {j:x.get(j,0)+t*y.get(j,0) for j in (x.keys()|y.keys())}
def Fgrad(x):
    p=prod(x,x,True)
    return {j:g*u for j,u in p.items() if abs(j)<=3}
def G(x):
    cube=prod(prod(x,x),x)
    return {j:(1+9*j*j)*x.get(j,0)+cube.get(j,0)/6 for j in range(-3,4)}
def dot(x,y):return sum(a*y.get(-j,0) for j,a in x.items())
def force(x,y):
    f=Fgrad(x)
    assert h*dot(f,f)/4<F(1,100)
    return dot(f,add(add(y,x,-1),G(x),h))/2
def bridge(x,m,y):return force(x,m),force(m,y)
def cross(p):
    # Degree 210 retained branch, exactly rational. exp(-A) cancels on closed accepted cycles.
    a=F(1)
    for j in range(210,0,-1):a=1+a*p/j
    return a
def main():
    m,u,w=F(1,2),F(1,16),F(1,16)
    X=cosine(m-u);Y=cosine(m+u);Z=cosine(m,w);Z0=cosine(m+u,w)
    A=bridge(X,Z,Y); B=bridge(Y,Z,X); C=bridge(X,Z0,X)
    assert force(X,Y)==force(Y,X)==0
    for f,t in ((bridge(X,cosine(m,-w),Y),A),(bridge(Y,cosine(m,-w),X),B),(bridge(X,cosine(m+u,-w),X),C)):
        assert f==tuple(-u for u in t)
    assert 2*(sum(A)-sum(B))==3*g*9*m*u*w==F(27,25600)
    print('two elementary scores per bridge',A,B,C)
    print('true fixed-sign log-odds difference',2*(sum(A)-sum(B)))
    def val(pair,s):return cross(s*pair[0])*cross(s*pair[1])
    def mean(pair,t):return sum(val(pair,s*t)*val(C,s) for s in (-1,1))/2
    def pairs(a,b):
        mp,mn=[(p+q)/2 for p,q in zip(a,b)]
        rp,rn=[(p-q)/(p+q) for p,q in zip(a,b)]
        d=mp*mn/(mp+mn)**2*(rp-rn)**2
        return rp,rn,d
    fixed=pairs([val(A,s) for s in (1,-1)],[val(B,s) for s in (1,-1)])
    mix=pairs([mean(A,s) for s in (1,-1)],[mean(B,s) for s in (1,-1)])
    for name,xyz in (('fixed sign',fixed),('even mixture',mix)):
        assert xyz[-1]>0
        print(name,'retained conditional direction +,-, variance',*[float(v) for v in xyz])
        print(name,'variance interval',r(xyz[-1]))
    def bias(P):
        a,b=val(P,1),val(P,-1)
        return (a-b)/(a+b)
    parity=abs((bias(A)-bias(B))*bias(C))/2
    assert parity>F(55,10**9)
    print('absolute parity probability gap',r(parity))
    print('weak-drive even contrast coefficient / g^2',float((sum(A)-sum(B))*sum(C)/(g*g)))
if __name__=='__main__':main()
