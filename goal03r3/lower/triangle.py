"""One-step odd T moment transfer bounds with unchanged passive gate."""
from gain import sh,h,w,sqrt,R,iv
from joint import matrix,invbound,F,rr
from math import prod
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r18'))
import wick as wk
def one():
 # T's directional derivatives in the two drifts
 wk.weights=(100,100,100)
 pol=wk.wick()
 f2,b2=[sum(F(C[0],den) for C,den in [wk.measure(c,d)[1][0] for c,d in bank]) for bank in pol]
 f=R('1.875')*sqrt(rr(f2))
 b=R('1.875')*sqrt(rr(b2))
 print('A(F), A(G)',f,b)
 Q=(10,19,46)
 N=(6,12,24)
 t=R('.0018')
 D=sh.D
 force=sh.Drive(0)
 fx=[sqrt(R(next(force.f[i] for i in sh.P if sh.q[i]==s))/(10000*D**2)) for s in Q]
 X=lambda s,p:sh.hc(1,p)/sqrt(R(Q[s]))
 G=lambda s,p:sqrt((p-1)*(Q[s]+sh.hc(1,p)**2*R('4.168')/2))
 A=lambda s,p:R('1.875')**(R(2)/p)*sh.hc(2,p)*fx[s]
 U=lambda s,p:G(s,p)+A(s,p)
 H0=h*sqrt(f**2+b**2)+h**3*prod(U(s,6) for s in range(3))
 H1=R(0)
 H2=R(0)
 H3=w**3/24
 F1=h*f
 F2=R(0)
 F3=R(0)
 for i in range(3):
  j,k=(i+1)%3,(i+2)%3
  H0+=h*h*X(i,6)*U(j,6)*U(k,6)
  H1+=w*(1/sqrt(R(24*Q[j]*Q[k]))+h/sqrt(R(N[i]))*(X(j,4)*U(k,4)+U(j,4)*X(k,4)+h*U(j,4)*U(k,4)))**2
  H2+=w**2/24*(X(i,2)+h*U(i,2))**2
  F1+=h**2*A(i,6)*(X(j,6)*G(k,6)+G(j,6)*X(k,6)+h*G(j,6)*G(k,6))
  F2+=w*(h/sqrt(R(N[i]))*((X(j,4)+h*G(j,4))*A(k,4)+A(j,4)*(X(k,4)+h*G(k,4))))**2
  F3+=w*w/24*h*h*A(i,2)**2
 residual=(H0+sqrt(H1+H2+H3)/2)/t
 full=sqrt(H0**2+H1+H2+H3)
 drift=(sqrt((F1+h**3*prod(A(s,6) for s in range(3)))**2+F2+F3)+R('.00182')*full)/t
 print('H0,H1,H2,H3, drift parts',*[float(x.b) for x in (H0,H1,H2,H3,F1,F2,F3)])
 print('D, full, drift',*[float(x.b) for x in (residual,full,drift)])
 # Separate deterministic displacement in proposal mean.
 v=[1/sqrt(R(s+1)) for s in Q]
 sigma=sqrt(sum(R(sh.v[l])/D for l in sh.P))
 cubic=[sqrt(6*R(sh.cube("x","x","x",next(j for j in sh.P if sh.q[j]==s)))/D**3)/6 for s in Q]
 def B(i,p):
  return R('1.875')**(R(2)/p)*(sh.hc(1,p)*sigma**2*v[i]/2+sh.hc(3,p)*cubic[i]+sh.hc(2,p)*fx[i])
 S=prod(1-h*s for s in Q)
 # Exact Wick second for the non-linear one-leg term, spectral weights matched to the other legs.
 wk.weights=tuple(prod(1000-Q[j] for j in range(3) if j!=i) for i in range(3))
 poly=wk.wick()
 def norm(poly):
  return sqrt(rr(sum(F(C[0],den) for C,den in [wk.measure(c,d)[1][0] for c,d in poly])))
 polye=poly[1]
 for index,val in zip((0,1,2),wk.weights):
  for term in list(polye[1][0]):
   if tuple(sorted(wk.k[i] for i in term))==wk.orbit:
    polye[1][0][term]+=300*val*Q[index]*wk.common
 d0=h*R('1.875')*sqrt(norm(polye)**2+norm(poly[0])**2)/10000
 d0+=h**3*prod(B(i,6) for i in range(3))
 print('B6, B8, d0',*[float(x.b) for x in [B(i,6) for i in range(3)]+[B(i,8) for i in range(3)]+[d0]])
 R1=R(0)
 R2=R(0)
 # Count Gaussian 4th for quadratic vector norm.
 abc=[a for a in __import__('itertools').product(*[[i for i in range(123) if wk.k[i]==K] for K in wk.orbit]) if sum(wk.momentum[i] for i in a)==0]
 mu=R(0)
 for i in range(3):
  j,k=(i+1)%3,(i+2)%3
  d0+=h*h*X(i,6)*B(j,6)*B(k,6)
  pairs=[(a,b) for a in abc for b in abc if a[i]==b[i]]
  def contractions(a,b,c,d,l):
   return int(a[l]==b[l] and c[l]==d[l])+int(a[l]+c[l]==122 and b[l]+d[l]==122)+int(a[l]==d[l] and b[l]==c[l])
  cnt=sum(contractions(a,b,c,e,j)*contractions(a,b,c,e,k) for a,b in pairs for c,e in pairs)
  Tjk=R('1.875')**R('.5')*R(cnt)**R('.25')*v[j]*v[k]/24
  R1+=w*((1-h*Q[j])*(1-h*Q[k])*Tjk+h/sqrt(R(N[i]))*(X(j,8)*B(k,8)+B(j,8)*X(k,8)+h*B(j,8)*B(k,8)))**2
  R2+=w*w/24*((1-h*Q[i])*X(i,4)+h*B(i,4))**2
  mu+=h*h*R('.02')*abs(Q[j]+Q[k]-Q[i]-1)*(R(1)/Q[j]+R(1)/Q[k])
 print('R1,R2,d0,mu',*[float(x.b) for x in (R1,R2,d0,mu)])
 Tnorm=1/sqrt(R(24)*prod(Q))
 drift_d=(1-S)*Tnorm/2+d0
 gate_d=(R(4)/27*R('.00912'))**R('.25')*sqrt(R1+R2+H3)
 dbar=(drift_d+gate_d)/t
 Fconstant=F1+h**3*prod(A(s,6) for s in range(3))
 mbar=(h*f+mu+h**3*(prod(A(s,6) for s in range(3))+sum(A(i,6)*G((i+1)%3,6)*G((i+2)%3,6) for i in range(3)))+sqrt(R('.008767'))*sqrt(Fconstant**2+F2+F3)+R('.00182')*full)/t
 print('dbar, mbar, drift_d, gate_d, parity price',*[float(x.b) for x in (dbar,mbar,drift_d,gate_d,(1-S)*Tnorm/(2*t))])
 return dbar,mbar,(1-S)*Tnorm/(2*t)
def zero_bounds():
 D=sh.D
 f=sh.Drive(0)
 m=R(f.m)/(100*D)
 sig=sqrt(R(sum(f.f.values()))/(10000*D**2))
 f0=sqrt(R(f.f[0])/(10000*D**2))
 sx=sqrt(R(sh.total("x","x"))/D)
 sy=sqrt(R(sh.total("y","y"))/D)
 sq=sqrt(R(sh.total("qy","qy"))/D)
 sb=sqrt(R(sum(sh.q[i]**2*sh.v[i] for i in sh.P))/D)*h
 t3=sqrt(6*R(sum(sh.cube('x','x','x',k) for k in sh.P))/D**3)
 r=lambda p:h*(m+sh.hc(2,p)*sig+(3*sx**3*sh.hc(1,p)+sh.hc(3,p)*t3)/6)
 Y=lambda p:sy*sh.hc(1,p)+r(p)
 Qy=lambda p:sq*sh.hc(1,p)+82*r(p)
 b=lambda p:sb*sh.hc(1,p)+r(p)
 xz=sqrt((123*w)**2/2+2*w*w*123*sx**2)+2*sqrt(w)*sx*sh.hc(1,4)*b(4)+sx*sh.hc(1,6)*b(6)**2
 # E (integral N^3)^2 <= 15 n^2 w^3
 zz=sqrt(15*123*123*w**3)+3*sqrt(3)*123*w*b(2)+3*sqrt(w)*b(4)**2+b(6)**3
 l=R('1.875')*(xz/4+zz/6+h/2*(Y(2)+Y(6)**3/6+Y(6)**2*Qy(6)/2+Y(10)**5/12))
 g=sqrt(1+R('3.37')/2)
 f4=sqrt(R('1.875'))*(m+sh.hc(2,4)*f0)
 f2=R('.02')*sqrt(R(123)**2+2*123)
 mu=(h*f2+R('.00182')*sqrt(w+h*h*g*g))/R('.60')
 delta=(h*(g+sqrt(R('.00182'))*f4)+w*l)/R('.60')
 print('l, mu0, delta0',l,mu,delta)
 return delta,mu
def green():
 # For a in [0,1], multiply the gap by (1+t)^16 after the substitution
 # a=(k+(k+1)t)/(64(1+t)). For a>=1 pair terms a^i, a^(16-i).
 from math import comb
 for k in range(64):
  for j in range(17):
   gap=0
   for i in range(17):
    sign=81*(i in (0,16))-10*(i<16)
    for l in range(max(0,j-16+i),min(i,j)+1):
     gap+=sign*64**(16-i)*comb(i,l)*comb(16-i,j-l)*k**(i-l)*(k+1)**l
   assert gap>0
def run():
 green()
 d,p=matrix()
 delta,mu,price=one()
 inv=sqrt(rr(d[0]/(d[0]*d[2]-max(map(abs,p[1]))**2)))
 v=R('.0368')
 z=(mu+(delta+price)*v)*R('8.5')
 up=sqrt((z*inv)**2+v*v)
 print('inverse bound, rate diff, z, cost',*[float(x.b) for x in (inv,delta*inv,z,up)])
 dx,mx=zero_bounds()
 for r in ('8.5','8.1'):
  factor=R(r)
  vx=sqrt(rr(invbound(d,p,(0,1,0))))
  vt=sqrt(rr(invbound(d,p,(0,0,1))))
  x0=factor*(mx+dx*v)
  t0=factor*(mu+(delta+price)*v)
  assert dx*vx<1 and delta*vt+R('.04')<1 and factor**2*dx*delta*vx*vt<1
  X=(x0+factor*dx*vt*t0)/(1-factor**2*dx*delta*vx*vt)
  T=t0+factor*delta*vx*X
  Xr=F(int(float(X.b)*10**6)+1,10**6)
  Tr=F(int(float(T.b)*10**6)+1,10**6)
  assert X<rr(Xr) and T<rr(Tr)
  result=sqrt(v*v+rr(max(invbound(d,p,(0,Xr,Tr)),invbound(d,p,(0,Xr,-Tr)))))
  assert result<(R('.395') if r=='8.1' else R('.429'))
  print('factor, x, t, combined norm',r,float(X.b),float(T.b),result)
if __name__=='__main__':run()
