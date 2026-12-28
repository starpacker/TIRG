"""Cross W1,Wq true y-shift: rigorous source L4 and spatial Wick operator."""
from pathlib import Path
import sys,json,math
# Reuse exact tensor bound and positive polynomial definitions, before execution/output.
exec((Path(__file__).parent/'shift_moment_bound.py').read_text().split("base=json.loads")[0])
def upward(x):return F.from_float(math.nextafter(float(x),math.inf))
def sqrtup(x):return upward(float(iv.sqrt(I(x)).b))
# A_a = avg F² M^(2a). Exact two-copy Mehler spatial covariance.
p=Path(__file__).parent/'SPATIAL_MONOMIAL_L4.json'
if p.exists():
 q=json.loads(p.read_text());AA=[upward(q['A_L4_upper'][str(k)])for k in (0,2,4)]
 scope='exact monomial spatial Mehler'
else:
 q=json.loads((Path(__file__).parent/'SPATIAL_L4.json').read_text());t=upward(q['A_L4_upper'])
 AA=[t/(19*v*v),t/(14*v),t]
 scope='coarse A positive-sum majorant; no monomial file'
# B_b=avg M^(2b). Exact Wick norm using source Fourier covariances.
sv=sum((1-h*int(q))**2*si for q,si in zip(Q,s))
msp={tuple(int(x)%13 for x in k):si*(1-h*int(q))**2 for k,si,q in zip(W,s,Q)};pp={(0,0,0):F(1)};mom=[F(1)]
for j in range(1,7):
 N0=defaultdict(F)
 for p,a in pp.items():
  for q,b in msp.items():N0[tuple((x+y)%13 for x,y in zip(p,q))]+=a*b
 pp=N0;mom.append(pp.get((0,0,0),F(0)))
def bl4(k):
 return sqrtup(sum(((F(factorial(k),factorial(j)*2**((k-j)//2)*factorial((k-j)//2))*sv**((k-j)//2))**2*factorial(j)*3**j*mom[j] for j in range(k%2,k+1,2)),F(0)))
BB=[bl4(k)for k in (0,2,4,6)]
wr=json.loads((Path(__file__).parent.parent/'MH_WEAK_B_GATE_WDIFF_WICK.json').read_text())
# Guarded input from separate audited W1 normal-order proof; extra decimal ulp upward.
W1=sqrtup(sum((upward(r['guarded_display'])*3**(r['source']+r['noise'])for r in wr['rows']),F(0)))
Wq=upward(json.loads((Path(__file__).parent/'WQ_BOUND.json').read_text())['Wq_L4_upper'])
ret={}
for wname,n,w in [('W1',5,W1),('Wq',7,Wq)]:
 out={}
 for name,poly in [('Ad_Bt',pm(Ad,Bt)),('Al_Bd',pm(Al,Bd))]:
  total=F(0)
  for (a,b,p),c in poly.items():
   # base ≤ L4(Wcomp)^2 L4(avg F² M^2a) L4(avg M^2b)
   m=n+2+a+b;fac=F(1)
   for j in range(p):fac*=K2(m+3*j)
   total+=c*w*w*AA[a]*BB[b]*fac
  out[name]=float(sqrtup(total*(h/24)**2))
 ret[wname]=out
result=dict(scope=scope+'; source W1 guarded normal-order input and Wq strict triangle L4; actual y-shift cross with both corrections',A_L4=[float(x)for x in AA],B_L4=[float(x)for x in BB],W1_L4=float(W1),Wq_L4=float(Wq),rows=ret)
print(result,flush=True);(Path(__file__).parent/'SHIFT_CROSS_BOUND.json').write_text(json.dumps(result,indent=2)+'\n')
