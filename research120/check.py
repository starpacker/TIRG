import mpmath as mp
mp.mp.dps=65
c=4*mp.erfinv(mp.mpf('.6'))**2
def R(x):return mp.erfc(mp.sqrt(x)/2)/2
coef=(c/4+mp.mpf('.5'))/24
print('target',mp.nstr(c,26),'shift',mp.nstr(coef*(-mp.mpf(24)/5),26))
def run(n):
 e=mp.findroot(lambda u:u*mp.coth(u/2)-2-c/n,mp.sqrt(6*c/n))
 rho=e/2/mp.sinh(e/2)
 # middle measure uniform, all formulae evaluated independently
 f=lambda t:(rho*mp.sinc(e*t))**n/(t*t+mp.mpf('.25'))
 r=mp.quad(f,[0,1,2,4,8,16])/(2*mp.pi)
 k=-2*e**4/15
 rem=r-R(c)-n*k*mp.diff(R,c,2)/24
 print(n,*[mp.nstr(x,18) for x in (r,rem*n**2,-(r-R(c))*n/(mp.diff(R,c)*c))])
 assert abs(rem*n*n)<1
for n in [128,256,512,1024,2048]:run(n)
# Two-channel exact normal shift, signals (e,e^2). True log ratio 2(e X+e^2 Y).
for n in [128,512,2048,8192]:
 x=(mp.sqrt(1+2*c/n)-1)/2
 assert abs(2*n*(x+x*x)-c)<mp.mpf('1e-57')
 r=R(2*n*x)
 print('curved',n,mp.nstr((r-R(c))/(-mp.diff(R,c)*(c/n)),16),mp.nstr(c/2,16))
