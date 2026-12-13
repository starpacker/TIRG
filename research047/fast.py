from pathlib import Path
src=Path(__file__).with_name('run.py').read_text()
code="""
def tail(X,F):
 x=inv(X)
 a=np.sqrt(avg(x*x))
 b=np.max(abs(x))
 f=np.sqrt(avg(inv(F)**2))
 rho=128
 R=4.75
 assert .073*(1+(rho+1/rho)/2)<R
 p=a+R
 q=b+R
 g=82*a+R+p*q*q/6
 w=g+.02*f+2.28+2.68*R
 r=.001*w
 t=11.1*r
 m=p+r
 u=q+t
 G=(82.123+u*u/6)*m
 mu=.205+.00025*(G*G+g*g+12.99*(m*m+.246))+(r*t*t*(m+p)+1.476*r*m+3*.246**2)/24
 grad=.0005*((82.123+u*u/2)*G+12.99*m)+(3*t*t*(m+p)+r*t*t+1.476*(r+m))/24
 return 4*np.array([mu,.002*grad**2])*rho**(-5)/(1-1/rho)
"""
src=src.replace('data=[]',code+'\ndata=[]').replace('31','5').replace('   if j in (0,32,63):','   if False:').replace('   assert (val','   lo-=tail(X,F);hi+=tail(X,F)\n   assert (val').replace('bounds.csv','fast.csv')
exec(src)
full=np.loadtxt(here/'bounds.csv',delimiter=',')
assert (full[:,:4]==v[:,:4]).all()
print('max excess',abs(full[:,4:8]-v[:,4:8]).max(axis=0))
print('nested',np.all(full[:,4:6]>=v[:,4:6]),np.all(full[:,6:8]<=v[:,6:8]))
