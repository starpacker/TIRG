from mpmath import iv
iv.dps=55
Q=iv.mpf
R=Q(2300);n=Q('1e13');k=Q('6e15')
e=Q('1e-10')
assert 1-2*n*(e/600)**2>Q('.99')
assert iv.log(R/1200)>Q('.6')
w=4*Q('.326')/(5*Q('.000074'))
print('worst attenuation needed',w,w**4*Q('.326')/5)
assert w**4*Q('.326')/5+10000<2*n*Q('.6')
d=1-iv.exp(-R**2/(2*k))
t=2*(1-iv.exp(-(Q('1.09')*R)**2/(2*k)))/d-1
theta=iv.log(t+iv.sqrt(t*t-1))
assert theta>Q('.8')
loss=2*k*iv.log(8/d)+Q('.001')*(2*n/600)**2+iv.log(8)
print('theta loss',theta,loss)
assert loss<Q('1.43e18')
