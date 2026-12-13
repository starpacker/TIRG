from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research033/run.py').read_text()
code="""
from parity_reference import fft,ifft,freq
def avg(x):return x.mean(axis=(-3,-2,-1))
def verify(X,u,v):
 m=X+d*v
 x=ifft(X);y=ifft(m);r=y-x
 g=-mix_front(m)[0]+.123*m
 mu=.2042355+d/4*(dot(g,g)-dot(u,u)+12.99*(dot(m,m)+.246))
 mu-=(avg(r**3*(y+x)+1.476*r*y)+3*.246**2)/24
 grad=d/2*((freq+.123)*g+fft(y*y*ifft(g)/2)+12.99*m)
 grad-=fft((3*r*r*(y+x)+r**3+1.476*(r+y))/24)
 return np.stack([mu,np.sqrt(2*d*dot(grad,grad))],axis=1)
"""
src=src.replace('rows=[]',code+'\nrows=[]').replace('    for i,','    rows.extend(verify(X,u,v))\n    for i,').replace('     rows.append([4*k+i,n,s,dummy,xx,gg,xg,ww,L,r])','     pass')
exec(src.split('np.savetxt')[0])
q=np.loadtxt(here/'threshold.csv',delimiter=',')
err=np.max(abs(q[:,10:12]-np.array(rows)),axis=0)
print('max error',err)
assert max(err)<1e-12
