import numpy as np
n=2048
t=np.arange(n)*64/n
a=2.28*(1-np.exp(-.00268*t))/2.68
m=.000466-a/.16*.000067
s=(1-a/.16)*.000195+(a/.16)*.000164
J=(m-.000261982*(t<48)+a**4*3.37/16000).cumsum()*64/n
B=a**4*3.37/16000+.000005*35*a*a*np.sqrt(2*J)
def integ(y):return y.sum()*64/n
print('J, int J, B',J[-1],integ(J),integ(B))
print('rough',integ(2*m*J+s*np.sqrt(.408*2*J)+B))
z=np.arange(1,10000)/10000
f=-np.log1p(-z)
for L in [.01,.03,.05,.1,.2]:
    # E Az <= (m-s L) E z+s E(z²+2Lqz)/(2q)+ s q/2
    print('linear',L,np.max((z*z+2*L*z)/f))
def pde(c):
    r=1+12*c
    q=1-c/.25
    x=2*J
    d=np.maximum(0,(c-np.r_[c[1:],0])*n/64 + r*(.5-2*c)*m)
    return integ(B+r*m*x+(r*s)**2/(4*d))
for c0 in [.05,.1,.15,.2,.24]:
    print(c0,pde(c0*(1-t/64)),pde((1/(1/(1+12*c0)+(1-1/(1+12*c0))*t/64)-1)/12))
# take z <= h-.5 z², y <= .408h, optimize at contact
v=np.arange(.01,1,.01)
f=-np.log1p(-v)
h=2*J[:,None]
x=h*v/f
y=x*v
print('best',integ(B+np.max(m[:,None]*x+s[:,None]*np.sqrt(np.maximum(y-x*x,0)),axis=1)))
