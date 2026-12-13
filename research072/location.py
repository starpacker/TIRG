from trial import *
for i in (104,110):
 z=np.load(here/('movie%d.npz'%i))
 x,v=np.meshgrid(np.linspace(-3,3,121),np.linspace(-.45,.45,181))
 for j in np.where(~z['take'])[0]:
  a=np.polynomial.polynomial.polyval2d(x,x+v,z['A'][j])
  if a.max()>0:
   print(i,j,a.max(),abs(x[a>=0]).min(),abs(v[a>=0]).min(),a[:,60].max(),a[90].max())
   print("restricted",a[abs(x+v)<=3].max(),x[a>=0].min(),x[a>=0].max(),v[a>=0].min(),v[a>=0].max())
