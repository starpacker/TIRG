import numpy as np
m=.001883;v=2.574e-7
x=np.linspace(.0001,.6,60000)
for s in [150,165]:
 for h in [.004,.008,.012,.016,.02,.024]:
  B=(np.exp(s*h)-1-s*h)/h**2
  mask=x>h
  tail=np.minimum(np.exp(-np.maximum((1e7*x)**.25-12.4,0)**2/12.6),v/np.maximum(x-m,1e-6)**2)
  cost=np.sum(np.expm1(s*x[mask])*tail[mask])*1.e-5
  print(s,h,B*v/s,cost,B*v/s+cost)
