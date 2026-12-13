from pathlib import Path
src=(Path(__file__).resolve().parents[1]/'research054/interval.py').read_text()
exec(src.split("z=R('3.4')")[0])
loss=R('.008143')
sd=iv.sqrt(2*l)
for j in (23,24,25,26):
 z=R(j)/10
 c=z*(iv.exp(z/2)+1)/(iv.exp(z/2)-1)
 def g(x):
  return (1-iv.exp(-x))*x-c*(1-iv.exp(-x/2))**2
 a=z+iv.log(2)-iv.exp(-2*z)
 N=512
 h=(9-a)/N
 tail=R(0)
 for i in range(N):
  x=a+h*i
  u=x+h
  y=iv.log((iv.exp(u)+iv.exp(-u))/2)
  tail+=h*(phi((x-2*l)/sd)+phi((x+2*l)/sd))/sd*max(R(0),g(y))
 tail+=2*sd*phi((9-2*l)/sd)+4*l*up((9-2*l)/sd)
 ans=c*loss+3*total+R('1e-17')+iv.sqrt(2*p*(total+R('1e-18')))+tail
 print(j,ans,tail)
 if j==23:assert ans<R('.03911')
