from fractions import Fraction as F
# ln(4)=2 ln(2)=4 sum_{k>=0} (1/3)^(2k+1)/(2k+1)
l=4*sum(F(1,3**(2*k+1)*(2*k+1)) for k in range(14))
k=F(3,5)*l
I=F("0.000050166841455940633973")
assert k>16580*I
assert F(18,25)>14352*I
print("exact conditional independent A lower >=16581 movies")
