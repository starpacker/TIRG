from fractions import Fraction as F
from math import isqrt,factorial
S=10**12
pi=F("3.14159");n=F("4.189");n2=F("2.514");t=F(".234");a2=F(".0972")
cz=F(1,18)-a2/16;cq=F(1,18)-a2/12;cg=9-F(216,25)*a2
def root(x):
    return F(isqrt(x*S*S//1)+1,S)
assert sum(F(20**k,factorial(k)) for k in range(22))>2000001
from math import floor
def pair(Z,Q,G):
    A=B=0;M=1024
    for i in range(1,M+1):
        p=F(i,M)+F(2,100000)
        h=9*p*p
        Bh=h*h+t*t+h*Z/3+F(".0144")*h*G+Q/36
        assert Bh>4
        cap=(h+Z/6+F("1.000001")*root(Bh))/2
        v=4*pi*F((i**3-(i-1)**3),3*M**3)*(1-F(2,100000))**3/cap
        A+=v*S//1
        B+=v*F((i-1)**2,M**2)*(1-F(2,100000))**2*S//1
    return F(A,S),F(B,S)
g=F(0)
for row in [('12','228','2.11','.635','.315'),('8.70','166','1.78','.700','.339'),('8.34','158','1.73','.710','.343'),('8.28','157','1.73','.712','.344')]:
    Z,Q,G,Amin,Gmin=map(F,row)
    margins=[8*g+cz*Z*Z-n-t*Z,cq*Q*Q/Z+F(5,3)*g*g-t*Q-3*n*Z,(cg/Z+F(5,486))*G*G-t*G-n2]
    A,B=pair(Z,Q,G)
    print(row, 'margins',[float(x) for x in margins], 'floors',float(A),float(B))
    assert min(margins)>0 and A>Amin and B>Gmin
    g=Gmin

z=F("8.125");Q=z*z;gl=F(".353");gu=F(".526")
assert 9-F(216,25)*a2>0
assert t>2*F(5,486)*gu
G2=(n2+t*gu-F(5,486)*gu*gu)/cg
ca=F(1,6)-F(4,25)*a2
cg2=F(16,25)*a2/36*F(5,9)
assert t>2*cg2*gu
Ag=(n2+t*gu-cg2*gu*gu)/ca
P3=(t*Q+3*n*z-F(5,3)*gl*gl)/cq
assert G2<F(".322816") and Ag<F("17.44913") and P3<F("2472.774")
drift=root(81*G2+t*t*z)+root(P3)/18+F(".312")*root(9*Ag-F(5,9)*gl*gl)
assert drift<F("11.829") and drift/(2*F("4.188"))<F("1.413")
print("moment caps",str(G2),str(Ag),str(P3),float(drift))
