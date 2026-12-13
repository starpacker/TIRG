from mpmath import iv
iv.dps=32
R=iv.mpf
for t in ['.048','100','1000','10000','15000','20000']:
 e=R('12.25')/(iv.exp(R('1.4')*R(t))-1)
 ans=R(200)*iv.exp(10*R(2013)/11)*e**(R(1)/11)
 print(t,ans)

