from mpmath import iv
iv.dps=38
R=iv.mpf
sqrt=iv.sqrt
exp=iv.exp
from itertools import product
qs=[1+9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9]
n=123;h=R('.001')
assert R('4.168')**3*15<1090 and R('4.168')**4*105<R('3.66')**8
for q,m,lo in [(10,6,1388),(19,12,1388),(46,24,1514)]:
 assert qs.count(q)==m
 gain=lambda k:1+R(k)/m
 rem=h/4*sqrt(gain(6)*R('3.37')*15*n*n*408471)+h/8*sqrt(gain(6)*1090*15*n**3)+h/12*sqrt(gain(6)*6710*15*n**3)+h*h/48*sqrt(gain(10)*R('3.37')*945*n**5)
 U=sqrt(gain(2)*5520**2)+sqrt(gain(6)*2/3*7009*R('3.37'))+rem
 L=sqrt(8)*lo-rem
 W=h/4*sqrt((4+R(8)/m)*432000+n*n+2*940*R('2.6'))
 fourth=lambda z:sqrt(sqrt(z))
 j=fourth(gain(4)*(408471**2+2*sum(v**4 for v in qs)))+fourth(gain(4)*3)*R('3.66')**2*sqrt(n)/2
 j+=h/12*fourth(gain(12)*10395*n**6)
 W1=h*h/8*(j*j+145*R('2.69')*n*sqrt(3*gain(4)))+h**3/64*sqrt(gain(8)*34*105*n**4)
 W2=R('1e-7')*sqrt(210*gain(8))*(123+R('.0005')*6495)**2
 r=(sqrt((U/L)**2-1)*W+U/L*(W1+W2))
 loss=L*exp(-r)*h*sqrt(h/8)
 offset=h/2*(q+R('1.685')+R('.0004')*246)
 print(q,rem,L,U,W,W1,W2,r,loss,offset,1+offset-loss)
 assert loss>offset
 assert 1+offset-loss<R({10:'.988670',19:'.990170',46:'.997826'}[q])
