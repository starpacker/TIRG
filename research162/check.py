from cover import *
X=data()
assert X.shape==(12,393216)
assert X[4].max()<14.999 and X[1].max()**4<524.99 and X[7].max()<124.99 and X[10].max()<649.99
print(X.max(1))
for h in (1,1.25,1.5,1.75):
 m,t,v=compute(X,h)
 bad=(m>.0499)|(t>.1899)
 print(h,bad.sum(),m.max(),t.max(),v.max())
 if h==1.5:assert not bad.any()
