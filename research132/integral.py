from radial import *
def old(t):
 w=(10**7*R('.94')*t/64)**R('.25')
 assert w>R('15.66')
 z=R('3.99')+(w-R('15.66'))/R('1.87')
 c=R('1.87')/(w*z)
 return R(94)/6*4*(c+3*c*c+6*c**3+6*c**4)*up(z)
def H(t,u,k):
 r=old(t) if t>R('.410') else R(1)
 if k:r=min(r,static(t,k))
 h=iv.sqrt(2*u)
 ans=[]
 for m in (1,2):
  lo,hi=1000,23000
  while hi>lo+1:
   mid=(lo+hi)//2
   if low(R(mid)/1000)>r*m/2:lo=mid
   else:hi=mid
  y=R(lo)/1000
  assert low(y)>r*m/2 and y>h
  ans.append(up(y-h)+up(y+h))
 return ans
def table(choose):
 out=[]
 for A,B,n in [(290,340,50),(340,510,170),(510,750,120),(750,1500,100),(1500,4000,100),(4000,38400,100)]:
  dx=R(B-A)/(1000*n)
  for i in range(n):
   a=R(A)/1000+i*dx
   k=choose(float(a.mid))
   f,m=H(a,a+dx,k)
   out.append((a,dx,f,m))
 front=total=R('1e-9')
 for a,dx,f,m in reversed(out):
  front+=dx*f
  total+=dx*(f+m)
  if a<R('.511'):yield a,f,front,total


