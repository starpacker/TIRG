from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
p=Path(__file__).resolve().parent.parent/'fn_tail_actual_A_symmetric_bridge/check.py'
e={'__file__':str(p)};exec(p.read_text().split('out={}\nfor kind')[0],e)
W=e['W'];WS=e['WS'];sub=e['sub'];neg=e['neg'];K=e['K'];V=e['V'];s=e['s'];gn=e['gn'];sqrtup=e['sqrtup'];D=e['D'];prod=e['prod'];d=e['d'];add=e['add'];anchors=e['anchors'];nr=e['nr']
a=lambda k:K(k)+F(5,2)
def c(k,l):
 q=neg(e['e']['add'](k,l))
 if k not in WS or l not in WS or q not in WS:return F(0)
 return F(2*(K(l)-K(k)))/(a(k)+a(l)+a(q))
Vt={}
for p in W:
 v=V(p,'sum')
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  x=a(k)*c(k,neg(p));v[tuple(sorted((k,l))) ]-=x
  if p==(0,0,0):v[()]+=x*s(k)
 Vt[p]=v
for name,p in anchors.items():
 vf=F(0);dot=defaultdict(F)
 for k in W: vf+=sum(gn(prod(p,Vt[k])).values());add(dot,prod(d(p,k),Vt[k]))
 caps=[sqrtup(D*vf),sqrtup(D*sum(gn(dot).values()))]
 print(name,'trial force rows',list(map(float,caps)),[str(x)for x in caps],flush=True)
 if name=='q':assert caps[0]<F('44.032001') and caps[1]<F('12.301171')
sq=F(1)/F('74.5'); rr=[F('.249'),F('2.873'),F('2.477')]
mult=sqrtup(D*sq)*sum((sqrtup(F(n+1))+sqrtup(F(n)))*sqrtup(v) for n,v in zip((0,2,4),rr))
assert mult<F('4.503')
rfq=F('.483'); fee=lambda g,n:F('.001')*(F('4.503')*F(g)+rfq*F(n))
assert fee('2.193063','.219640')<F('.009982') and fee('3.065384','.320666')<F('.013959')
assert fee('3.216661','.464531')<F('.01472')
print('directed rounded caps and score-only fees verified',str(mult),flush=True)
