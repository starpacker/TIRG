from anchor import p,q,np
p=np.array(p,float);q=np.array(q,float)
s=np.arange(205)[:,None]*.5
c=np.exp(s)
B=p+c*q
D=p-q
W=.5*c/(1+c); W[0]*=.5
def norm(d,b):return np.sqrt(np.sum(W*d*d/b))
z=norm(D,B)
for scale in [1e-5,.01,.1,.3]:
 dd=D+scale*(p+q)*np.sin(np.arange(16))
 bb=B*(1+.25*np.cos(s))
 t=norm(dd,bb)
 a=max(0,.75**.5*t-scale*205**.5)
 b=1.25**.5*t+scale*205**.5
 print(scale,a*a,z*z,b*b)
 assert a<=z<=b
