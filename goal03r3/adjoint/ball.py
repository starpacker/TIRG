from cube import *
q=K+2.
a=np.sqrt(1-2*h*q)
def col(x):return x[:,None]
def dot(x,y):return col(scalar(x,y))
def rad(x):return col(np.sqrt(norm(x)))
def f2(x):return col(np.sqrt((x*x).mean((1,2,3))))
def fi(x):return col(np.abs(x).max((1,2,3)))
def f6(x):return col((np.abs(x)**6).mean((1,2,3))**(1/6))
C=(1/q).sum()**.5
P=(1/q**2).sum()**.5
kmax=K.max()
Const=np.sqrt((K/q).sum()/3)
def prepare(fn,X,z0,g):
 Y=X*a+z0
 T=g[None,:]
 U,Uy,ell,G,H,F,_=fn(X,Y)
 B=fn(Y,X)[5]
 d0=(1-a)/h*X-G
 xx=space(X);yy=space(Y);D=yy-xx; y2=yy*yy
 J=spec((xx/2+D/3)*D**2-.5*h*space(H)*y2)-h*(K+1)*H
 def HG(x,v):return (K+1)*v+.5*spec(x*x*space(v))
 def DF(x,v):return .02*(spec(space(x)*space(v*K)+space(K*x)*space(v))-K*spec(space(x)*space(v)))
 def DT(x,v):return .02*(spec(space(x*K)*space(v)+space(x)*space(v)*0)+K*spec(space(x)*space(v))-spec(space(x)*space(K*v)))
 def movement(X,xx,T):
  x2=xx*xx
  Q2=.5*.786*f6(xx)*T*T+.697*T**3/6
  G0=np.sqrt(84)*T+.5*C*T*f2(x2)+Q2
  # derivative control of active part
  M=0.
  for k in range(3):
   M=M+space(X*force.wave[:,k]*3j)**2
  gradmax=fi(M)**.5
  F1=.04*gradmax*T
  F2=.02*Const*T*T
  return G0,Q2,F1+F2,F2,gradmax
 GX,GX2,FX,FX2,DXi=movement(X,xx,T)
 l1=(1-a)/h-K-1
 Dm=rad(d0)+T*np.max(l1/np.sqrt(q))+.5*C*T*f2(xx**2)+GX2
 t=1.001*T+h*np.sqrt(q.max())*Dm
 HY,HY2,BY,BY2,DYi=movement(Y,yy,t)
 d=T*np.sqrt(2*h+np.max((1-a)**2/q))+h*Dm
 di=T*np.sqrt(2*h*123+np.sum((1-a)**2/q))+h*np.sqrt(123)*Dm
 # J full variations
 y4=f2(y2)**.5
 d4=f2(D*D)**.5
 v1=C*T*d4**2/2+np.sqrt(123)*d*f2(yy*D)
 v2=C*T*d*d4*123**.25+.5*np.sqrt(123)*di*d*rad(2*Y-X)+di**2*d/3+.5*C*T*di*d
 v3=h/2*(2*C*t*f2(yy*space(H))+np.sqrt(123)*P*t**2*rad(H)+np.minimum((fi(yy)+C*t)**2,np.sqrt(123)*(y4+np.sqrt(P)*t)**2)*HY)
 J0=h*82*HY+v1+v2+v3
 # Gate and weight
 gate1=h/4*(GX*(2*rad(G)+GX)+HY*(2*rad(H)+HY))
 gate2=(np.sqrt(P)*(T+t)*(d4+123**.25*d)**3+(f2(xx**2)**.5+y4)*(123**.25*d)*(3*d4**2+3*d4*123**.25*d+(np.sqrt(123)*d*d)))/24
 gate=np.minimum(1,np.maximum(0,gate1+gate2-col(ell)))
 q0=q[61]
 logw=col((q0-1)*norm(X)/2-U)
 logw=np.minimum(1.5*(q0-1)**2,logw+T*rad((q*X-G)/np.sqrt(q))+(q0-1)*T*T/(2*q0))
 W=np.exp(logw)/1.27
 # rank-one inflation
 s=np.sqrt(.0005)*Dm
 l=(s*s+s*np.sqrt(s*s+4))/2
 B0=np.sqrt(1+l)*np.exp(s*s/(2*l))
 # scalar contractions
 b0=dot(G+H,B)/2
 dB0=(T*rad(HG(xx,B)/np.sqrt(q))+t*rad((HG(yy,B)+DT(Y,G+H))/np.sqrt(q))+(GX2+HY2)*rad(B)+BY2*rad(G+H)+(GX+HY)*BY)/2
 bx=(abs(dot(J,F))+rad(J)*FX+J0*(rad(F)+FX))/2
 by=(abs(dot(J,B))+rad(J)*BY+J0*(rad(B)+BY))/2
 # |S| in both directions
 sx=rad(F)+FX;sy=rad(B)+BY
 def score(F,G,X,Y,FX,FX2,GX,T):
  p=Y-X+h*G
  v0=abs(dot(p,F))+d*rad(F)+h*GX*rad(F)
  v1=T*rad(DT(X,p)/np.sqrt(q))+rad(p)*FX2+(d+h*GX)*FX
  return (v0+v1)/2
 Sx=score(F,G,X,Y,FX,FX2,GX,T)
 Sy=score(B,H,Y,X,BY,BY2,HY,t)
 DFB=rad(DF(Y,B))+.04*((DYi+Const*t)*9*BY+Const*t*rad(B*np.sqrt(K)))
 B1=.5*(h*sy**2*(82+(fi(yy)+C*t)**2/2)+DFB*(rad(X-Y+h*H)+d+h*HY))
 B2=.5*h*.04*(DYi+Const*t)*9*sy**2
 return locals()
def scalaru(d,time):
 globals().update({k:v for k,v in d.items() if k not in ('T','X','Y','t','d','Z','g','l')})
 X,Y,T,t=[d[k] for k in ('X','Y','T','t')]
 import cube;cube.q=q
 c=cubic[:,time]; dc=cubic[:,time+1]-c
 def U(X,delta,c,l):
  A=grad(X,c);A[:,61]+=l
  h1=col(np.sqrt(abs(X)**2@hessq(c)))
  h2=col(np.sqrt(abs(X)**2@hessqq(c)))
  c2=global2(c)
  s=delta*rad(A/np.sqrt(q))+delta**2*h2/2+c2*delta**3/(3*np.sqrt(q[61]))
  return rad(A),A,s,h1*delta+c2*delta**2
 xo=col(value(X,time));yo=col(value(Y,time)); dx=col(value(X,time+1))-xo
 nx,Ax,du,dAx=U(X,T,c,diag[time])
 ny,Ay,dv,dAy=U(Y,t,c,diag[time])
 _,Am,_,dAm=U((X+Y)/2,(T+t)/2,c,diag[time])
 _,dU,ddu,_=U(X,T,dc,diag[time+1]-diag[time])
 A=(Ax+Ay+4*Am)/6
 dA=(dAx+dAy+4*dAm)/6
 # residual amplitudes
 mid=(abs(xo+yo)+du+dv)/2
 x1=abs(xo)+du;y1=abs(yo)+dv
 x2=1+.5*x1*x1;y2=1+.5*y1*y1
 us=abs(dx)+ddu
 BU=-dot(G,A)+2*lap[time]*(col(X[:,61].real)/6+col(Y[:,61].real)/3)
 HA=rad(A)
 def hess(X,r):return (grad(X+r,c)-grad(X-r,c))/2
 def shift(X,Y):
  return np.sqrt(rad((X+a*Y)/np.sqrt(q))**2+2*h*rad(Y)**2)*T+h*Dm*rad(Y)
 rx=-hess((2*X+Y)/6,G)-(K+1)*(A-B/2)-dU/h
 ry=-hess((X+2*Y)/6,G)+.5*(HG(yy,B)+DT(Y,G+H))
 rx[:,61]+=lap[time]/3;ry[:,61]+=2*lap[time]/3
 ddu2=ddu-T*rad(dU/np.sqrt(q))
 dfirst=shift(rx,ry)+C*T*f2(xx**2)*rad(A-B/2)/2
 dsecond=.5*col(np.sqrt(abs(G)**2@hessqq(c)))*(T*T+T*t+t*t)/3+ddu2/h
 dsecond+=(GX+HY)*BY/2+GX*dA+GX2*rad(A-B/2)+HY2*rad(B)/2+BY2*rad(G+H)/2
 gategrad=A-(F+B)/2
 gateprice=abs(dot(gategrad,J))+rad(J)*(dA+(FX+BY)/2)+J0*(rad(gategrad)+dA+(FX+BY)/2)
 both=abs(BU+b0-dx/h)+dfirst+dsecond+gateprice+gate*us/h
 bu=abs(b0)+dB0+by
 D=ny+dAy
 SD=D*sy
 diff=abs(xo-yo)+shift(-Ax,Ay)+du+dv-T*rad(Ax/np.sqrt(q))-t*rad(Ay/np.sqrt(q))
 normpart=.5*np.maximum(ztime[time],y1*y1-ztime[time])
 nxpart=.5*np.maximum(ztime[time],x1*x1-ztime[time])
 def costs(S,N):
  Ac=h*N**2/4
  p2=(S*S/2+Ac)
  p3=S*(S*S/6+Ac)
  p4=S**4/24+S*S*Ac/2+Ac*Ac/2
  return p2/3+p4/5,S/2+p3/4,S/3+p3/5,.5+p2/4,1/3+p2/5,S/4
 po,pe,c1,c2,c3,c4=costs(Sy,sy)
 qo,qe,*_=costs(Sx,sx)
 yo1=po*bu+c1*B1+c3*B2
 ye1=pe*bu+c2*B1+c4*B2
 odd=both+normpart*bu+nxpart*bx+yo1*y2+ye1*y1+SD*((1+po)*y1+pe)+qo*bx*x2+qe*bx*x1
 even=mid*both+.5*diff*(bu+bx+us/h)+.5*(abs(ztime[time+1]-ztime[time])+us**2)/h
 even+=(rad(A-B)+dA+BY)*D+yo1*y1+ye1*y2+SD*(po+pe*y1)+qo*bx*x1+qe*bx*x2
 return h*odd,h*even,locals()
if __name__=='__main__':
 tmp,fn=force.prepare()
 rng=np.random.default_rng(974)
 NN=int(sys.argv[1])
 X=aux(rng,NN)/np.sqrt(q)
 Z=np.sqrt(v)*aux(rng,NN)
 g=np.array([0,.125,.25,.5,.75,1.,1.5,2,3])
 env=prepare(fn,X,Z,g)
 OO=[];EE=[]
 for ti in [0,5,16,32,47,63]:
  O,E,m=scalaru(env,ti)
  OO.append(O);EE.append(E)
 for i in ['Dm','dB0','dfirst','dsecond','gateprice','both','bu','B1','diff','D','SD','ye1','yo1','Sx','Sy','J0','sy','BY','W','B0','bx','by','gate']:
  r=m.get(i,env.get(i));print(i,np.mean(r,0).round(3))
 print('odd',O.mean(0).round(4))
 print('even',E.mean(0).round(4))
 for arr in [OO,EE]:
  r=(env['W']*np.mean(np.array(arr)**2,0))**.5
  print('qnt',np.quantile(r*env['B0'],[.5,.9,.99,.999,1],0).round(4))
