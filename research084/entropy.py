from fractions import Fraction as F
# Four lag-one adjacent increments of cosine and sine q=10.
# normalize squared increment by twice lag
r=F(1,4)
mu=8*(1+r)
tr=8*(1+r)**2+3*r*r
var=2*tr+8*F('.024')*2*mu
gap=8*F('.00958')
t=gap/var
assert t*mu<F('.027')
lb=t*gap-F('1.029')*t*t*var/2
print(float(var),float(t),float(lb))
assert lb>F('.000097')

