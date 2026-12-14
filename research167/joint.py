from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research042/clock.py').read_text().split(' print(j')[0].replace('.000466','.00045609').replace('.000067','.00006839').replace('5.132e-9','3.078e-9')
exec(s.split('for j in range')[0])
for j in range(64):
 a=F(228*j,100000)
 b=1-F('.99732')**j
 u=F('2.28')/F('2.68')*b/F('.16')
 r=u/2
 lam=F(0);rad=F(0)
 if j:lam=F('.067')*F('.00228')*j/(u*F('.16'))
 if j:rad=(F('.008767')-F('.067')**2+(F('.067')-F('.008767'))/j)*(F('.00228')*j/(u*F('.16')))**2
 d=gap*(1-2*lam)-2*sqrt(rad*v)
 M=up((1+eps)*(m-r*(gap+d))+(1+1/eps)*F(1,10**7)*(a**3/F('.12'))**2)
 assert d>0 and (1-r)*F('2.698e-8')+r*F('1.891e-8')>=(1-r)*(v+gap**2-d**2)+r*(1-r)*v
 ss=sqrt((1-r)*F('2.698e-8')+r*F('1.891e-8')-r*(1-r)*v)
 sd=up((1+eps)*(ss+r*sqrt(v+gap**2-d**2)))
 old=up((1+eps)*(ss+r*sqrt(v)))
 oldM=up((1+eps)*(m+u*err)+(1+1/eps)*F(1,10**7)*(a**3/F('.12'))**2)
 def cost(m,s):
  W=m*m+s*s
  Z=m*X+s*sqrt(Y-X*X) if X*X*W<=Y*m*m else sqrt(W*Y)
  return Z+W
 Y=up(Y+12*min(cost(M,sd),cost(oldM,old)))
 X=up(X+2*M)
print(float(X),float(Y))
assert X<F('.055200') and Y<F('.016990') and gap**2*(F('.008767')-F('.067')**2)>v*F('.067')**2
