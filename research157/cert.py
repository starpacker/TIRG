from mpmath import iv
iv.dps=32
R=iv.mpf
sqrt=iv.sqrt
exp=iv.exp
theta=R('.012')
beta=R('.645')-16*theta
u0=1476/beta
L=5200
ut=1476*sqrt(u0*L)/(beta*L-1476)*exp(theta*(u0-L))
at=380*exp(R('51.964')-76)
cut=R('.02')*(R('3.76')*380+122)
bad=cut*sqrt(at/380)
def energy(t,p):
 V=R('.372')*(sqrt(324)+sqrt(218))**2
 M=t-V-2*p*sqrt(R('.372')*9/64)
 assert M>0
 return (3647+11+4*29039/M+V/(t-V)*256*29039*p*p/(p*p-3647)**2)/2500
r=R(2)/3
a=R('.35')
q=1-2*a*r
T=R('.001')
z=2*a*T*cut
K=sqrt(123)
# (u+d)^2 <= 1.05 u^2+21 d^2
B=K/2*(R('1.05')*sqrt(L)+21*K*z*z)+R('.04')*9*sqrt(11)*(sqrt(380)+9*z)
err=R('1.05')*K/2*sqrt(ut)+R('.04')*9*sqrt(11)*sqrt(at)
# averaged over time RMS
b=a*T*B*sqrt(r/3)
e=a*(bad+T*cut*err/sqrt(3))
s=R('.22')
w=a*a*r+b*b/s
t=875*q/(q+w)
C=energy(t,240)
val=(sqrt((1+s)*(q+w)*C)+e)**2
print('u',ut,'B',B,'b',b,'err',e,'t',t,'C',C,'v',val,'kl',(R('.016')-T)*R('.026087')/R('.016')+T*val)
assert val<R('1.36127') and (R('.016')-T)*R('.026087')/R('.016')+T*val<R('.025818')
