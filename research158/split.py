from math import exp,sqrt
r=2/3
c=.02*(3.76*380+122)
def energy(t,p):
 V=.372*(sqrt(324)+sqrt(218))**2
 M=t-V-2*p*sqrt(.372*9/64)
 if M<=0:return 1e9
 return (3647+11+4*29039/M+V/(t-V)*256*29039*p*p/(p*p-3647)**2)/2500
def opt(T,a,s):
 q=1-2*a*r
 z=2*a*T*c*exp(2.04*T)
 # visible cubic (||X||4 +||D||4)^2
 B=sqrt(6)/2*(5200**.25+123**.25*z)**2+.04*9*sqrt(6)*(sqrt(380)+9*z)
 b=a*T*exp(2.04*T)*B*sqrt(r/3)
 w=a*a*r+b*b*(1+1/s)
 t=875*(q+s/3)/(q+s/3+w)
 v=(sqrt((q+s/3+w)*energy(t,260))+.0005)**2
 return .026087+T*(v-.026087/.016),T,a,s,B,z,v
for T in (.003,.004,.005,.006,.008,.016):
 print(min(opt(T,i/100,j/100) for i in range(10,46) for j in range(4,43)))
