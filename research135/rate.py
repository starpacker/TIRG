from fractions import Fraction as F
p=F(3);q=F(3,2);k=q*(1+p)
B=F(162,10**4)
assert 12744*B<F('206.5') and max(k*k,36)*B<1
assert F(2,9)*F('.016')*k*k*F('206.5')+8*413<3331
print('log second moment <3331; rate 7/10')
