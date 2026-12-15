"""Later parity clocks using increasing threshold prices against saved excesses."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'goal03r18'))
from clock import rr,R,F,iv,early,excess,mills,quantile,probability,poly,ndtri

def ordinary(n):
 c=R(n)/64
 y=early(n)
 prev=R(0)
 for (x,E),(x2,E2) in zip(excess,excess[1:]):
  h=c*rr(x2)
  w=iv.sqrt(2*h)
  # Use a numerical slope only to propose the threshold.
  q=(E-E2)/(x2-x)
  assert 0<q<1
  z=R(round(-ndtri(float(q)/2)*10**5))/10**5
  s=iv.exp(w*z)
  b=iv.exp(-2*h)*(s-1/s)**2/4
  cost=iv.exp(2*h)*(mills(z-2*w,14)+mills(z+2*w,14))-2*(2*b+iv.exp(-2*h))*mills(z,15)
  assert cost>0
  # Price may be enlarged, never reduced.
  u=int(float(b.b)*10**8)
  u+=max(10,u//10**12)
  a=R(u)/10**8
  assert a>b
  if a.b<prev.a:a=prev
  assert a.a>=prev.a
  y+=c*(rr(x2-x)*cost+2*(a-prev)*rr(E))
  prev=a
  if x2 in (F('1.6'),F('2.24'),F('2.56'),F('3.008')):
   ue=iv.sqrt(y)
   vo=iv.sqrt(y+1-iv.exp(-2*n*R('.001771')))
   hit=mills(quantile(probability(x2))-w,10)
   err=poly(hit)
   print('n,stop,U-1,V,active hit,continuous instantaneous cost',n,*[float(t.b) for t in [h,ue,vo,hit,err]],flush=True)
   yield x2,ue,vo,hit,err

def claim(n,row):
 u,v,p,e=row
 caps={
  60:('.258','.508','1.280e-10','4.961e-6','.0007393'),
  64:('.289','.535','2.113e-10','8.062e-6','.0005670')}
 a,b,q,c,d=map(R,caps[n])
 assert u<a and v<b and p<q and e<c
 low=R('.0029416')-a*R('.0030301')-b*R('.0027865')-c
 assert low>d
 print('instantaneous lower',n,low)
def rejection():
 k=R('.008767')
 p=1-(1-iv.sqrt(k/2))**4
 u=R('.289');v=R('.535');hit=R('2.113e-10')
 for j,(z,ca,co) in enumerate([(p,'.3631','.262'),(6*k,'.1172','.1228'),(4*k,'.0883','.1002'),(k,'.0358','.0501')],1):
  active=z+u*iv.sqrt(z*(1-z))+hit
  cut=v*iv.sqrt(z)+2*hit
  print('at least',j,'passive,active,odd charge',float(z.b),float(active.b),float(cut.b))
  assert z<R('.5') and active<R(ca) and cut<R(co)
 q=list(map(R,['11.67','20.67','47.67']))
 w=list(map(R,['-.115','-.195','-.92']))
 r=[iv.exp(-t/250) for t in q]
 M=sum(w[i]*w[j]*(1-r[0]*r[1]*r[2] if i==j else r[i]*r[j]-r[3-i-j]) for i in range(3) for j in range(3))
 s=iv.sqrt(M/(12*q[0]*q[1]*q[2]))
 print('passive OU orbit RMS',s)
 assert s>R('.0010454') and s<R('.0010455')
if __name__=='__main__':
 for n in [60,64]:
  *_,(x,*row)=ordinary(n)
  assert x==F('3.008')
  claim(n,row)
 rejection()
