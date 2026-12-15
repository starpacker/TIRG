"""Passive joint density ratios. Endpoint quartic geometry and Gaussian bridge."""
from math import isqrt
from mpmath import iv
from itertools import product
iv.dps=40
R=iv.mpf
scale=10**10

def ceildiv(a,b):
 return (a+b-1)//b

def up_t(i,n):
 # v <= i/n. z(v)=v(1+sqrt(122 v)), in fixed-point with scale = n*10**10
 a=n*scale
 b=i*scale
 z=i*(scale+isqrt(122*i*scale**2//n)+1)
 D=z*a*(z*a+12*b*(a-2*b))
 c=6*b*(a+b)+z*a+isqrt(D)+1
 return min(scale,ceildiv(scale*c,2*((a+b)**2+z*a)))

def lower_Z(k):
 s=R('2.67')
 v=sum(1/(t+s) for t in k)
 y=sum(iv.log((R(t)+2)/(t+s)) for t in k)/2
 val=iv.exp(y+(s-1)*v/2-v*v/8)
 assert val>R('1.27615')
 return val

def envelope(m=128,n=2048):
 # uniform for 0<=time<=.004
 q=[9*sum(v*v for v in x) for x in product(range(-3,4),repeat=3) if sum(v*v for v in x)<=9]
 assert len(q)==123 and sum(q)==6372
 lower_Z(q)
 d=R('1.00046')
 assert d*(1-4*R('70.25')*R('.004')**2/iv.pi**2)>1
 trace=R('29.75')*123+sum(q)//2
 # y_i bounds 1.00046 A(v) at right endpoint
 y=[ceildiv(100046*(119*scale+162*up_t(i,n)),400000) for i in range(1,n//2+1)]
 # t=1, v>=.5
 y.append(ceildiv(100046*281*scale,400000))
 out=[]
 for j in range(m+1):
  u=R(j)/(250*m)
  z=250*m*scale
  val=max(ceildiv(scale*6*n*(z//2+j*t)**2,(n+i)*z*z) for i,t in enumerate(y))
  H=iv.exp(R(val)/scale-R('55.5')*u+d*trace*u*u/3)/R('1.27615')
  out.append(H)
 return out

def triangle(grid):
 # Upper integral of piecewise linear interpolation against weight 2(1-x)
 m=len(grid)-1
 return sum((3*(m-i)-1)*a+(3*(m-i)-2)*b for i,(a,b) in enumerate(zip(grid,grid[1:])))/(3*m*m)
def run():
 H=envelope()
 r=list(map(iv.sqrt,H))
 for i in range(0,len(H),16):
  print('lag, H, sqrtH',i/((len(H)-1)*250),float(H[i].b),float(r[i].b))
 print('triangle',triangle(H),triangle(r))
 assert H[-1]<R('11.276') and r[-1]<R('3.358')
 assert triangle(H)<R('4.741') and triangle(r)<R('2.158')
 assert all(v<R(t) for v,t in zip(r[::32],['1.875','2.004','2.295','2.736','3.358']))
if __name__=='__main__':run()
