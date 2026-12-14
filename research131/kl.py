from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research074/positive.py').read_text().split("s=(root/'research055")[0])
r=R('3.99')+(iv.sqrt(iv.sqrt(10**7*R('.94')*R('38.4')/64))-R('15.66'))/R('1.87')
assert r>21
assert 10*up(r)<low(R(20))
assert 2*64*R('.009')*129**2*iv.sqrt(2*up(20-iv.sqrt(R('76.8'))))<R('1e-9')
total+=R('1e-9')
front+=R('1e-9')
loss=R('.001443')
sd=iv.sqrt(2*l)
for j in range(23,32):
 z=R(j)/10
 c=z*(iv.exp(z/2)+1)/(iv.exp(z/2)-1)
 def g(x):
  return (1-iv.exp(-x))*x-c*(1-iv.exp(-x/2))**2
 a=z+iv.log(2)-iv.exp(-2*z)
 N=2048
 h=(9-a)/N
 tail=R(0)
 for i in range(N):
  x=a+h*i
  u=x+h
  y=iv.log((iv.exp(u)+iv.exp(-u))/2)
  tail+=h*(phi((x-2*l)/sd)+phi((x+2*l)/sd))/sd*max(R(0),g(y))
 tail+=2*sd*phi((9-2*l)/sd)+4*l*up((9-2*l)/sd)
 ans=c*loss+total+R('1e-17')+iv.sqrt(p/2*(front+R('1e-18')))+tail
 print(j,ans,tail)
 if j==28:assert ans<R('.007245')

