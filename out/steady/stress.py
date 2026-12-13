from kernel import *
from parity_reference import mask
import importlib.machinery
radial=importlib.machinery.SourceFileLoader("radial","radial.tmp").load_module()
x=mask[None].astype(complex)/np.sqrt(123)
for h in [.001,.0005]:
 for m in [6,8,9,10,10.5,11,15,18,20,30,40,60,90]:
  a=[]
  for model in [radial,importlib.machinery.SourceFileLoader("smooth","smooth.tmp").load_module()]:
   b,f,H=model.terms(x*m,h);y=x*m+h*(b+.02*f)
   a.append(model.evaluate(x*m,y,h)[0][0])
  branch=scale(x*m,h)>=.5
  b,f,H=terms(x*m,h,branch); y=x*m+h*(b+.02*f)
  a.append(evaluate(x*m,y,h,branch)[0][0])
  print(h,m,H[0],*a)
  if m==30:assert a[0]<-1e5 and a[2]==0
  assert a[2]>=-1e-8
