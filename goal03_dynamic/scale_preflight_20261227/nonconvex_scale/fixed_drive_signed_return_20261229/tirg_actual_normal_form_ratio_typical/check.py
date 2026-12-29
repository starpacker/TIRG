from fractions import Fraction as F
loss=F(27)*F('.0012')*3/4
assert loss==F('.0243')
assert F(1,9)*(1-loss)>F('.1')
a=F('.01');z=F(40)
br=54+(2+4*a)*z-F('.1')*z*z
assert br<-1
z0=1/(16*F('.0012'))
assert z0==F(625,12)
assert a*(z0-40)==F(29,240)
print("actual radial tail constants and typical U comparison exact PASS")
