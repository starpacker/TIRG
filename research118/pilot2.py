import numpy as n
for g in [.6,.65,.7,.75,.8,.85,.9]:
 u=n.linspace(.0001,6,100000)
 e=n.maximum(n.tanh(u)-g,0)
 t=(e/u).max()
 lam=n.arange(.03,.5,.001)
 L=n.log1p(1/lam)
 k=L*.684*(1+(2*(1+lam)*L)**(-31/32))
 a=lam[n.where(k<g*8/3)[0][0]]
 # shifted excess by .00032
 y=.01786
 h=((t*y**.25+(.000322*(1-g))**.5)*.29)
 b=.008*(1-g)
 print(g,t,a,h,b,(1+a)*(.00133+g*.00391+(.03587+h+b)**2/(4*(3*g-1))))
