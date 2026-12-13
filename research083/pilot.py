from math import sqrt,exp
n=123; h=.001
for q,m,lo in [(10,6,1388),(19,12,1388),(46,24,1514)]:
 # L2 of U
 gain=lambda k:1+k/m
 rem=h/4*sqrt(gain(6)*3.37*15*n*n*408471)+h/8*sqrt(gain(6)*1090*15*n**3)+h/12*sqrt(gain(6)*6710*15*n**3)+h*h/48*sqrt(gain(10)*3.37*945*n**5)
 # gain for squared chaos <= (1+2k/m) if pure chaos; Cauchy separate
 U=sqrt(gain(2)*5520**2)+sqrt(gain(6)*2/3*7009*3.37)+rem
 L=sqrt(8)*lo-rem
 # W0
 W=h/4*sqrt((4+8/m)*432000+n*n+2*940*2.6)
 # W1
 j=(gain(4)*3)**.25*(408471**.5+.5*(1090**(1/6)+1)**2*n**.5)
 # need x^8
 j=(gain(4)*3)**.25*(408471**.5+.5*3.66**2*n**.5)
 j+=h/12*(gain(12)*10395*n**6)**.25
 W1=h*h/8*(j*j+145*2.69*n*sqrt(3*gain(4)))+h**3/64*(gain(8)*34*105*n**4)**.5
 W2=1e-7*sqrt(105*gain(8))*(123+.0005*6495)**2*2
 r=(sqrt((U/L)**2-1)*W+U/L*(W1+W2))
 print(q,rem,L,U,W,W1,W2,r,L*exp(-r)*h**1.5/sqrt(8))
