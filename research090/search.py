import numpy as np
T=np.linspace(9,81,60)[:,None]
A=np.arange(0,1501,2)[None,:]
f=np.minimum(.0062*A,.0004*A/np.maximum(.001,1-.0336*np.sqrt(A)))
def check(a,b,k,p=2):
 d=.757*b*T+(b+.9514*a)+a/T-(a+b*T)**2/T
 g=(122*a+6372*b-d*A)/(1+np.exp(k-(a/T+b)*A/2))
 v=g/p+f-1
 return v.max(),np.unravel_index(v.argmax(),v.shape)
for t in [.01,.02,.03,.04,.06,.08]:
 print(t,min((check(a,a*t,k)[0],a,k) for a in np.arange(.05,1,.05) for k in range(2,35)))
