from fractions import Fraction as Q
# exp(-a Delta)=1/2, conjugate phases +/- i or both -1
def f(k, step):
    return Q(k,2**k)*(0,1,0,-1)[k*step%4]
for n in range(1,101):
    assert any(f(k,1) for k in (n,n+1))
    assert f(n,2)==0
    assert f(n,1)+8*f(n+2,1)+16*f(n+4,1)==0
print("100 Jordan windows, recurrence and exact alias verified")
