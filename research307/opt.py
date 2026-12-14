from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research307/factor.py').read_text().split('for j in range(21)')[0])
import sys
sys.path.insert(0,str(root/'research308'))
from fix import thresholds
new={int(round(float(a.mid)*100)):r.b for a,r,z in thresholds()}
new.update({10*k:v for k,v in table.items()})
G=[0]+sorted(new)
new[0]=R(1)
def optimum(j,p):
 power=R('.5')-1/R(p)
 f=[0]
 for i,k in enumerate(G[1:],1):
  f.append(min(f[u]+float(new[x].b)**float(power)*math.sqrt((k/50)**j-(x/50)**j) for u,x in enumerate(G[:i])))
 return f
def bound(j,p):
 power=R('.5')-1/R(p)
 f=optimum(j,p)
 k=1400; v=R(0)
 while k:
  i=G.index(k)
  x=min(G[:i],key=lambda x:f[G.index(x)]+float(new[x].b)**float(power)*math.sqrt((k/50)**j-(x/50)**j))
  v+=new[x]**power*iv.sqrt(((R(k)/50)**j-(R(x)/50)**j)/math.factorial(j))
  k=x
 y=R('1.1')
 v+=R('7.62e-50')**power*iv.sqrt((28*y)**j/math.factorial(j))/(1-y**(R(j)/2-64*power))
 return v
for j in range(1,21):
 print(j,*[math.ceil(float(bound(j,p).b)*1e12+1)/1e12 for p in [4,8]],flush=True)
