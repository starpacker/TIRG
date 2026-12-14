import math
def run(T,a,b,s=math.sqrt,exp=math.exp,R=float):
 V=R('.026087')/R('.016')
 # thresholds
 L=5700
 M=410
 u0=R(1476)/R('.453')
 ut=1476*s(u0*L)/(R('.453')*L-1476)*exp(R('.012')*(u0-L))
 at=M*exp(R('51.964')-R('.2')*M)
 lam=R('.008')*M/R('.9514')-1
 d=exp(T*lam)
 # ||D||_p<=2TGd ||v||_p
 # linear terms
 B=s(6)*(s(L)/2+R('.36')*s(M))
 # tails: E U |D|^2 <= sqrt(E U^2 E D^4)
 E=s(6)/2*s(s(L*ut*7101))+R('.36')*s(11)*s(s(M*at*7101))
 # quadratic cubic visible and quadratic drive regardless of flag
 # ||projection X D^2|| <= sqrt(6) ||X||2 ||D||4^2 <= sqrt(738) U^.25 D^2
 # improve via ||D||_{8/3}^2 <= 123^.25 D^2
 R4=s(s(123))
 F=s(6)/2*R4*s(s(L)*7101+(s(L)*ut)**(R(1)/3)*R(84678500)**(R(2)/3))+R('1.62')*s(11)*s(7101)
 J=s(6)/6*s(123)*s(84678500)
 # upper Riemann bound for monotone terms
 n=512
 total=0
 for i in range(n):
  x=R(i+1)/n
  g=x*(a+(b-a)*x/2)
  h=T*g*d
  y=a+(b-a)*R(i)/n
  e=E*h+2*F*h**2+4*J*h**3
  # core current residual + visible linear
  c=V*(R(1)/3+R(2)/3*(1-y)**2+2*s(2)/3*B*h+(B*h)**2)
  total+=(s(c)+e)**2
 return (R('.016')-T)*V+T*total/n
if __name__=='__main__':
 for T in [.003,.004,.005,.006,.008,.010]:
  print(T,min((run(T,i/20,j/20),i,j) for i in range(0,21) for j in range(i,21)))
