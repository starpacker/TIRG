from line import *
from mpmath import iv
import sympy as sy
iv.dps=36
R=iv.mpf
def val(a):
 a=Q(a);return R(a.numerator)/a.denominator
def shift(p,a,h):
 return [sum(math.comb(i,k)*p[i]*a**(i-k) for i in range(k,len(p)))*h**k for k in range(len(p))]
def mul(p,q):
 z=[R(0)]*(len(p)+len(q)-1)
 for i,a in enumerate(p):
  for j,b in enumerate(q):z[i+j]+=a*b
 return z
def poly(p,x):
 a=R(0)
 for t in p[::-1]:a=a*x+t
 return a
def calc(V,ff,data):
 v=iv.sqrt(1/(500*val(V)))
 t2=val(ff)/5000000
 r=sy.symbols('r')
 def interp(z,n):
  a=sy.Poly(sy.interpolate([(i-3,sy.Rational(x)) for i,x in enumerate(z)],r),r)
  assert a.degree()<=n
  return [val(a.nth(j))*v**j for j in range(n+1)]
 B,p,u=[interp(z,n) for z,n in zip(zip(*data),[6,2,1])]
 h=[[R(1)],u]
 for j in range(1,8):
  a=mul(h[-1],u)
  for k,c in enumerate(h[-2]):a[k]-=j*t2*c
  h.append([x/(j+1) for x in a])
 tests=[[R(1)]]+[mul(p,x) for x in h]
 def part(a,b):
  c=(R(a)+R(b))/2;w=(R(b)-R(a))/2
  g=shift(B,c,w)
  e=sum(abs(i) for i in g[1:])
  if abs(g[0])>e:
   if g[0]<0:g=[R(0)]*7
  elif w>R('1e-15'):
   return split(a,b)
  else:
   return [R([0,1])*poly(f,R([a,b]))*2*w for f in tests]
  g[0]+=c*c/2;g[1]+=c*w;g[2]+=w*w/2
  M=-g[0]+sum(abs(x)*6**i for i,x in enumerate(g[1:],1))
  if M>6:return split(a,b)
  z=[iv.exp(-g[0])]
  for i in range(1,24):z.append(-sum(j*g[j]*z[i-j] for j in range(1,min(i,6)+1))/i)
  m=[2*sum(z[k]/(k+j+1) for k in range(j%2,len(z),2)) for j in range(11)]
  er=R([-1,1])*iv.exp(M)*R(12)/(5*6**24)
  ans=[]
  for f in tests:
   t=shift(f,c,w)
   ans.append(w*(sum(x*y for x,y in zip(m,t))+er*sum(abs(x) for x in t)))
  return ans
 def split(a,b):
  c=(a+b)/2
  return [x+y for x,y in zip(part(a,c),part(c,b))]
 vals=part(-12.,12.)
 tail=[iv.exp(-72)/12,iv.exp(-72)]
 for j in range(2,11):tail.append(12**(j-1)*iv.exp(-72)+(j-1)*tail[-2])
 ans=[(a+R([-2,2])*sum(abs(x)*y for x,y in zip(t,tail)))/iv.sqrt(2*iv.pi) for t,a in zip(tests,vals)]
 print('B',*[float(x.mid) for x in B])
 for a in ans:print(float(a.mid),float(a.delta))
 return [[str(a.a),str(a.b)] for a in ans]
if __name__=='__main__':
 (here/'interval.json').write_text(json.dumps([calc(*x) for x in json.loads((here/'line.json').read_text())]))
