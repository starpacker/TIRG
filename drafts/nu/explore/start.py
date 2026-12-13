from math import sqrt,exp
def pre(H,l,h=.001):
 B=max(0,2*H-l**4/12)
 G=sqrt(82*B)+2.59*l**3/6
 F=min(.078*B,3.623*l*l)
 d=h*(G+F)
 y=l+2.59*d
 M=82+3.36*y*y
 v=246*h
 loss=v/4*y*(d+h*(G+M*d))+h/4*((sqrt(2*h)*(640+5.55*y*y)+sqrt(15*v**3)/6)**2+.75*y*y*v*v)
 c=.5-h*M/4
 L=h*h*M*F*F/(8*c)+45*d**4/(144*c) if c>0 else 1.e20
 return (loss+L,l,loss,L,F,G,d,M)
for H in [100,200,300,400,500,600,800,1000,2000]:
 print(H,max(pre(H,(24*H*i/100)**.25) for i in range(101)))
