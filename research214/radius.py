# replace the angular upper bounds only on intervals above the 1.38 anchor
def radius():
 data=radial.data
 levels=[round(100*float(x.mid)) for x,p in data]
 assert levels==list(range(100,181))+list(range(182,231,2))+list(range(235,351,5))
 assert low(R('4.06'))>upper(0,'0.000023794003734098134')
 den={}
 for j in range(74,119):
  u=R(j)**2/200
  den[j]=iv.exp(-u)*sum(u**i/factorial(i) for i in range(61))
 out=[]
 for i,m,(x,p) in zip([0]+levels,levels,data):
  if 138<=i<328:
   d=dist(R(i)/100,R('1.38'))
   for j,D in den.items():
    if m*j*j<=2000000:
     p=min(p,up(R('4.06')+d*j/10)/D)
  out.append((x,p))
 return out
radial.data=radius()
