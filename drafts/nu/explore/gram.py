from math import sqrt
def gram(H,B,G,h=.001):
 l=(24*H-12*B)**.25
 M=82+3.36*(24*H)**.5
 T=4*H-B
 F=min(.078*B,3.623*l*l,.493*G)
 d=h*(G+F)
 v=246*h
 # variance
 q=h*(T+F*l)+d*d+4*h*H
 s=2.59*(24*H)**.25*(d+h*G*(1+.493))
 loss=(v/4)*(q+sqrt(q*q+8/123*s*s))/2+h/4*((sqrt(2*h*(640**2+6495*(24*H)**.5+30.75*24*H))+sqrt(15*v**3)/6)**2+.75*(24*H)**.5*v*v)
 c=.5-h*M/4
 # complete square
 j=sqrt(M)*F/2+.791*h*(G+F)**2
 r=max(j/(2*c),sqrt(.75/T)*G*(G-F))
 L=h*h*r*(j-c*r)
 return (loss+L,B,G,F,loss,L,M)
for H in [100,200,300,400,500,600,800,1000,1500,2000,3000,4000,5000]:
 def at(B):
  l=(24*H-12*B)**.25;T=4*H-B
  a=T/l;b=sqrt(82*B)+2.59*l**3/6
  return max(gram(H,B,a+(b-a)*i/100) for i in range(101))
 print(H,max(at(2*H*i/100) for i in range(100)))
