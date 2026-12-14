from fractions import Fraction as Q
a=Q('.014');h=Q('.001')
s=123*a*a
r=123*a
assert s<Q('.16')**2
# x^3 bound rms via sup^2 norm
noise=2*a+h*(82*a+r*r*Q('.16')/6)
assert noise**2<2*h*Q('.7')**2
# unconditional observable force zero-mode cross bound via sup field
J=1+s+r*r*s/4
G=82*s+r*r*s/6
extra=Q('.02')*81*s*r
for N in (64,112):
 H=1+s/2-N*s+N*h*(J+G+extra)/2
 print(N,float(H),float(noise**2/(2*h)))
 assert H<Q('-.4')
assert (Q('.02')*287)**2/4<9
