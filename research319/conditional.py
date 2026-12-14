from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research318/triad.py').read_text().split('src=(root')[0])
exec((root/'research317/control.py').read_text().split('src=(root')[0])
def expect(i,M,F,a=a,b=b,c=c):
 C,L,V=coeffs[i]
 l=L+3*.002*C[(vec[c]==0).all(1)].sum()
 y=coordinates(M);u=coordinates(F)
 z=y[:,a]*y[:,b]
 t=(z*y[:,c]@C).real+l*M[:,0,0,0].real
 h=3*(z*u[:,c]@C).real+l*F[:,0,0,0].real
 return t[:,None],2e-5*h[:,None]
src=(root/'research316/prefix.py').read_text()
src=src[:src.index('  a=trial')]+'  return trialfn(i,x,0)\n'+src[src.index(' total=rho'):]
src=src.replace('  out=[]','''  out=[]
  center=source(z)[:,:3].sum(1)[:,None]*1e-5
  F=mix_front(z)[1]
  mu,cross=expect(i,m,F)''')
src=src.replace('   A,w,v,_=edge(z,y,innov)','''   A,w,v,r=edge(z,y,innov)
   a=.01*dot(innov,F)[:,None]
   b=.01*dot(r,mix_front(y)[1])[:,None]
   C=sign*(b-a-center)*rho(i,z)+rho(i,y)-1-sign*mu
   C+=trial*(cross-sign*a*(rho(i,y)-rho(i,z)))''')
src=src.replace('w*rho(i,z)))','w*rho(i,z))-.95*C)').replace("with_name('weights.npy')","with_name('scores.npy')")
exec(src)
