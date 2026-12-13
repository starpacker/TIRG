from fractions import Fraction as F
A=F('6195');b=F('.243')
assert F('.0004')*1215*12744<A
p=F(7);q=F(7,6);d=F(1,10)
k=q*(1+p*d);r=(1+d)*q;u=p*d
assert b*max(k,r,u)**2<1
# measure moment by upper sums
def integral(l,h):
 return sum((h-l)/500*A/2/(1-b*max((l+(h-l)*i/500)**2,(l+(h-l)*(i+1)/500)**2)) for i in range(500))
s=integral(F(1),r)*r/q
t=integral(-u,F(1))*u/p
flow=F('.016')*(p-1)/p**2*A*k*k/2
print(float(s),float(t),float(flow),float(s+t+flow))
assert s+t+flow<F('2013')


