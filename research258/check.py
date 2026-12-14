# Two real rotation blocks with frequencies g and 2g, same damping.
# Output exp(-t)*(cos(gt)-cos(2gt)), quadratic coefficient 3t^2 exp(-t)/2.
# At g*Delta=2*pi/3, all samples cancel. Test minimality at rational phases.
from fractions import Fraction as Q
def alias(x):
    return x%1 == (2*x)%1 or x%1 == (-2*x)%1
for n in range(1,101):
    for k in range(1,n+1):
        x=Q(k,n)
        assert alias(x)==((3*x)%1==0)
        if alias(x):
            assert all(alias(j*x) for j in range(1,51))
print("minimal positive blind phase in turns: 1/3")
