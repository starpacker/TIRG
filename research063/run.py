from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research062/flow.py').read_text()
code="""
  # Mean-zero under true Gibbs by coordinatewise integration by parts
  def divergence(X,g):
   L=.02*(-np.expm1(-.048))*md.mu
   return .5*L*L*(-X[:,0,0,0].real*g[:,0,0,0].real-1)
  den=divergence(X,f)
  rev=divergence(y,r)
  ez=.02*(-np.expm1(-.048))*md.mu
  def translate(X,g):
   H0=-g[:,0,0,0].real
   return ez*H0,.5*ez**2*(H0**2-1-dot(X,X)/2)
  c1,c2=translate(X,f)
  d1,d2=translate(y,r)
  def edge(t,L,P,D):
   return np.exp(-L)*((1+D)*np.cosh(t)+P*np.sinh(t))
  out=[]
  for P,D,Q,E in [(p[1],den,q0[1],rev),(p[2],den,q0[2],rev),(c1,c2,d1,d2),(p[2],p[2]**2/2,q0[2],q0[2]**2/2)]:
   flux=edge(t,L,P,D)-edge(u,B,Q,E)
   alt=sum(((1+s*P+D)*np.exp(s*t-L)-(1+s*Q+E)*np.exp(s*u-B))/2 for s in [-1,1])
   assert abs(flux-alt).max()<3e-15
   out.append(alpha*geom*flux)
  for i in range(4):rows.append([4*k+i,n,*[v[i] for v in out]])
"""
src=src[:src.index('  diff=')]+code+src[src.index('  X=np.where'):]
exec(src.split('print(')[0].replace('edge.csv','quad.csv'))
print(v[:,2:].mean(0),np.sqrt((v[:,2:]**2).mean(0)))
print('range',v[:,2:].min(0),v[:,2:].max(0))
