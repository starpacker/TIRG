exec(open(__file__.replace('total.py','high.py')).read())
m,c=load('research298/data.npy')[:2]
A0=load('research291/data.npy')[:,0]
center=A0*m+load('research299/data.npy').sum(1)+load('research300/data.npy')[:,:5].sum(1)
J=load('research291/data.npy')[:,3]
d=.004188430
t=w+d
rem=np.sqrt(3)*h*w+2*t*x+np.sqrt(5)*x*y
c2=load('research300/cost.npy')
base=c*A0+rem*J+c2*load('research293/data.npy')[:,3]**.5
one=r*a+np.sqrt(2)*a*h+np.sqrt(3)*h*t+2*t*x+np.sqrt(5)*x*y+b*b/2+np.sqrt(2)*b*f2
two=load('research300/data.npy')[:,5]+c2
def combine(v,center):
 high=np.linalg.norm(v,axis=0)
 full=np.linalg.norm([abs(m)+c,one,two,high],axis=0)
 local=np.linalg.norm(load('research280/v.npy')[7:9],axis=0)
 gate=.5*(full+high)*local+full*load('research282/result.npy')[:,0]
 error=base+high*A+gate
 for q in [center,base,gate,error]:
  print(np.mean(q*q)**.5)
 print(sum(center>error),sum(center< -error),np.linalg.norm(error)/np.linalg.norm(center))
 return np.array([center,error])
if __name__=='__main__':
 np.save(root/'research301/total.npy',combine(v,center))
