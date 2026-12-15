"""One joint bound per normalized triad using reciprocal tangents and the score."""
from shell import *
def certificate(L,sgn,shift):
 # lower bound sum d_i/p_i using score for negative d
 D=[sgn*(F(sum(L)-2*i,50)-shift) for i in L]
 N0=sum(max(-y,0) for y in D)
 neg=sum(-y*(1+i+F('1.631')/(4*size[i])) for i,y in zip(L,D) if y<0)
 def plane(v):
  w=[N0/2 for i in shell]
  A=-neg
  for i,y,t in zip(L,D,v):
   if y>0:
    A+=2*y*t
    w[shell.index(i)]+=y*t*t/size[i]
  return A,w
 def obj(v):
  a,w=plane(v[:3])
  return cost(np.array(list(map(float,w))),*v[3:])-float(a)
 start=[i+2.974 for i in L]
 a,w=plane(start)
 l,d=propose(w)
 res=minimize(obj,[*start,float(l),float(d)],method='Nelder-Mead',bounds=[(1.,100.)]*3+[(1.e-6,1.e4),(.6,3.78)],options=dict(maxiter=2000))
 v=[F(round(x*10000),10000) for x in res.x[:3]]
 A,w=plane(v)
 ans=sgn*(A-bound_shell(w))
 print(L,'lower' if sgn>0 else 'upper',float(shift),list(map(float,v)),float(ans),flush=True)
 return ans
def run():
 for j,L in enumerate([(9,45,72),(18,18,72),(9,36,45),(9,18,45),(9,9,18)]):
  low=certificate(L,1,F())
  hi=certificate(L,-1,F('.45'))
  assert low>F(['22.49','-8.16','23.72','4.82','5.88'][j])
  assert hi<F(['-12.68','-25.27','-8.96','-18.61','-9.15'][j])
 s=F('2.670105867352688')
 M=30*(1+s*F('1.2')**2)+5*(s*F('2.036')-1)**2/2
 assert M<F('13.95')**2
 print('conditional price',float(M),float(up(M)))
 B,C,D=[1+i+F('5.045')/2+F('1.631')/(4*size[i]) for i in (9,18,45)]
 assert F('.72')/D+F('2.88')/C>F('.14843')
 print('B curvature magnitude lower',float(F('.72')/D+F('2.88')/C))
 print('B normalized paired magnitude lower',float(F('.81')/F('.02534')-F('.63')*B-F('.27')*C))
if __name__=='__main__':run()
