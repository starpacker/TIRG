"""Certify conditional path postprocessing with given archived proposal corrections."""
from orbit import V,I,W,fun,lohi,minimum
from collections import defaultdict
import json,zipfile
load=lambda p:list(map(json.loads,open(p+'.jsonl')))
rows=load('direct')
ref={tuple(r[:3]):r[3] for r in load('roots')}
old={r[0]:r for r in load('unique')}
enc=load('enclosures')
rot={r['tag']:r for r in load('cert')}
obtained=defaultdict(list)
seedout=json.loads(zipfile.ZipFile('TIRG_Phase03_Fixed_Drive_Closeout.zip').read('refresh_audit/direction_bridge/SPLIT_FIELD.json'))['out']
ptr=2;cursor=0;margin=1;blocks=[]
for z in seedout:
 seed=z['seed']
 for b in range(2):
  current=[[W([None,x]) for x in enc[b][2]] for arm in range(2)]
  for step in range(14):
   for arm in (0,1):
    j,n,F=enc[ptr];ptr+=1
    assert j==step and n==4
    for i,x in enumerate(F):
     a,l,d,J,tag,beta,logr,u,h,c1,c2=rows[cursor];cursor+=1
     assert (a,l,d,J)==(seed,b*4+i,arm,j)
     a0,p=current[arm][i];a1,q=W([None,x])
     assert c1 in p and c2 in q
     R=I.exp(a1-a0+V(old[tag][6]));theta=V(1)-2*V(beta)
     H=minimum(V(1),R*(1+theta*q)/(1+theta*p))
     assert H.a-V('1e-12')<h and H.b+V('1e-12')>h
     assert u<H.a or u>H.b
     margin=min(margin,float(abs(H-u).a))
     take=(u<H.a)
     if take:current[arm][i]=(a1,q)
     obtained[a,l,d].append((p,q,R,H,theta,take,tag))
  ptr+=14+sum(z['di'][b]['branch_eval'])
assert ptr==len(enc) and cursor==448
def compare(row):
 t=ref[row]
 v=obtained[row]
 weights=[V(1)];states=[v[0][0]];post=[];odds=V(1)
 for j,(p,q,R,H,th,hit,tag) in enumerate(v):
  end=q if hit else p
  weights.append(weights[-1]*(1+th*p)/(1+th*end))
  states.append(end)
  rho=V(rot[tag]['ratio']) if tag in rot else R
  post.append((p+rho*q)/(1+rho))
  if j<12:
   rev=-v[11-j][4]
   if hit:odds*=minimum(R,(1+rev*p)/(1+rev*q))/H
   else:odds*=(1-minimum(V(1),R*(1+rev*q)/(1+rev*p)))/(1-H)
   print(j,rev,float(odds.mid),float(R.mid),float(H.mid),hit)
 print(row,odds,t["pal_odds"],states[12],t["anchorEnd"])
 z=states[0]+minimum(V(1),odds)*(states[12]-states[0])/2
 def accum(w,s):return sum(w)/len(w),sum(u*v for u,v in zip(w,s))/len(w)
 m,b=accum(weights,states)
 n,d=accum(weights[:-1],post)
 vals=dict(pal=z,pal_odds=odds,edge_mass=n,projected=d,mass=m,odd=b,plain=m*fun(b/m),orbit=n*fun(d/n),pal_upper=fun(z))
 for name,y in vals.items():
  assert y.a-V('1e-12')<t[name]<y.b+V('1e-12'),(row,name,t[name],y)
 return vals
data={k:compare(k) for k in obtained}
print('rows',cursor,'margin',margin)
def avg(L):return sum(L)/len(L)
for seed in [z['seed'] for z in seedout]:
 for field in ['plain','orbit','pal_upper','pal_odds']:
  print(seed,field,avg([d[field] for k,d in data.items() if k[0]==seed]))
for key,mass in [('pal',None),('odd','mass'),('projected','edge_mass')]:
 tot=0
 for i in range(8):
  block=[d for k,d in data.items() if k[1]==i]
  assert len(block)==4
  m=avg([r[mass] for r in block]) if mass else V(1)
  b=avg([r[key] for r in block])
  tot+=m*fun(b/m)/8
 print('combined',key,tot)
