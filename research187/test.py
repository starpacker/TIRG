from mpmath import mp
mp.dps=60
n=5
r=[mp.mpf(12+i)/16 for i in range(n)]
d2=sum((x-sum(r)/n)**2 for x in r)
omega=mp.mpf('.43')
noise=mp.mpf('.27')
# OU with unit stationary variance in each plane coordinate and rotational drift
C=4*d2*omega**2/(noise*(1+noise/n))
print('C',C)
for h in ['.1','.01','.001','.0001','.00001']:
 t=mp.mpf(h)
 P=mp.eye(2*n)*noise
 for i in range(n):
  for j in range(n):
   dt=(r[i]-r[j])*t
   c=mp.cos(omega*dt);s=mp.sin(omega*dt)
   P[2*i:2*i+2,2*j:2*j+2]+=mp.exp(-abs(dt))*mp.matrix([[c,-s],[s,c]])
 Q=P.T.copy()
 for i in range(2*n):
  for j in range(2*n):
   Q[i,j]=P[2*(n-1-i//2)+i%2,2*(n-1-j//2)+j%2]
 A=Q**-1*P
 D=(sum(A[i,i] for i in range(n*2))-2*n)/2
 print(h,mp.nstr(D/t**2,16),mp.nstr(D/t**2/C,10))
assert abs(D/t**2/C-1)<mp.mpf('.0001')

