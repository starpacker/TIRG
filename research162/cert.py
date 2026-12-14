from mpmath import iv
iv.dps=32
R=iv.mpf
def cdf(x):
 term=x
 v=x
 for j in range(1,100):
  term*=(-x*x)/(2*j)
  v+=term/(2*j+1)
 return R('.5')+(v+iv.mpf([-1,1])*abs(term))/iv.sqrt(2*iv.pi)
L=R('2.521')
a,b=R('-1.644'),R('-2.35')
assert cdf(a)>R('.05') and cdf(b)>R('.05')*(1-iv.exp(-L))/(2*L)
p=2*L*(cdf(a+R('.19'))+cdf(b+R('.19')))
print('cost',p)
assert p<R('.678')*2/3
z=R('4.09')
assert (1-cdf(-z))**393216<R('.0005')
for h in [1,R('1.25'),R('1.5'),R('1.75')]:
 print(h,cdf(-z-h),2*L*cdf(-z-h))
assert 2*L*cdf(-z-R('1.25'))<R('2.5e-7')
assert 2*L*cdf(-z-R('1.50'))<R('6e-8')
assert sum((1-R('.99732')**j)*R('2.28')/R('2.68') for j in range(1,65))/64<R('.481')*R('.146')
assert 2197*105*R('.246')**4<4**8
assert 3*R('816.942')**2<38**4
assert R('4.168')**(R(1)/3)<R('1.62')
