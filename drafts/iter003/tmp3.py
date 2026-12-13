import numpy as np,json
from collections import defaultdict
from math import exp,log1p
def f(a):return 2*a*np.arctanh(a)
cert={p['tag']:p for p in map(json.loads,open('cert.jsonl'))}
def analyze(rows):
 assert len(rows)==14
 a=rows[0][-2]
 poses=[a];w=[1.];pair=[];ts=[];hat=[];gains=[]
 odds=1.;wrong=1.
 for i,(_,_,arm,j,tag,beta,logr,u,h,p,q) in enumerate(rows):
  assert i==j and abs(a-p)<1e-13
  theta=1-2*beta;ts.append(theta)
  new=q if u<h else p
  weight=w[-1]*(1+theta*p)/(1+theta*new)
  assert 1/49<=weight<=49
  if i<12:
   # reverse with complementary arm and reversed index on the 12-step palindrome
   th=(1 if arm else -1)*(1-2*((11-i)//2+1)/8)
   if u<h:
    rev=min(1.,exp(-logr)*(1+th*q)/(1+th*p))
    odds*=exp(logr)*rev/h
    wrong*=exp(logr)*rev/h
   else:
    rev=min(1.,exp(logr)*(1+th*q)/(1+th*p))
    odds*=(1-rev)/(1-h)
  if i<12:print(i,th,odds,exp(logr),h,u<h)
  r=exp(logr)
  if i in (2,5,6,9):
   assert tag in cert
   r=np.mean(cert[tag]['ratio'])
  # Barker on proposal edge; expected M under corrected pre-step law
  pair.append((p+r*q)/(1+r))
  hat.append((p+exp(logr)*q)/(1+exp(logr)))
  gains.append(min(1.,r)*((f(p)+f(q))/2-f((p+q)/2)))
  w.append(weight);poses.append(new);a=new
 w=np.array(w);poses=np.array(poses);pair=np.array(pair);hat=np.array(hat)
 assert abs(w[-1]-1+np.dot(ts,np.diff(w*poses)))<1e-13
 v=w[:-1]
 def perspective(w,x):return w.mean()*f(w@x/w.sum())
 # End point reversal only for first twelve; not the full 14.
 end=poses[0]+min(1.,odds)*(poses[12]-poses[0])/2
 return dict(a0=poses[0],raw=f(poses[0]),mass=w.mean(),maxW=w.max(),minW=w.min(),odd=w@poses/15,
  plain=perspective(w,poses),edge=perspective(v,hat),orbit=perspective(v,pair),
  proposal=f(pair)@v/14,projected=pair@v/14,edge_mass=v.mean(),
  joint=perspective(np.r_[w/15,v/14],np.r_[poses,pair])*29/2,
  pal=end,pal_h=min(1.,odds),pal_wrong=min(1.,wrong),pal_upper=f(end),pal_odds=odds,
  avg_drop=v@np.array(gains)/14,
  anchorEnd=poses[12],step_weight=w.tolist(),step_odd=poses.tolist(),proposal_odd=pair.tolist())
def main():
 paths=defaultdict(list)
 for r in map(json.loads,open('direct.jsonl')):paths[tuple(r[:3])].append(r)
 out={k:analyze(v) for k,v in paths.items()}
 assert len(out)==32
 with open('roots.jsonl','w') as wr:
  for k,t in out.items():print(json.dumps([*k,t]),file=wr)
 for s in sorted({k[0] for k in paths}):
  rows=[t for k,t in out.items() if k[0]==s]
  print(s,len(rows))
  for j in rows[0]:
   if j in ('step_weight','step_odd','proposal_odd'):continue
   v=np.array([row[j] for row in rows])
   print(j,'%.11g %.11g %.11g'%(v.mean(),v.min(),v.max()))
  all4=[]
  for i in range(8):
   r,t=[out[s,i,a] for a in (0,1)]
   assert r['a0']==t['a0']
   all4.append([f((r['pal']+t['pal'])/2),(r['edge_mass']+t['edge_mass'])/2*f((r['projected']+t['projected'])/(r['edge_mass']+t['edge_mass']))])
  print('two-arm conditional',np.mean(all4,0))
 print('total conditional')
 for j in ('projected','odd','pal'):
  m={'projected':'edge_mass','odd':'mass','pal':None}[j]
  terms=[]
  for i in range(8):
   zs=[t for k,t in out.items() if k[1]==i]
   odd=np.mean([z[j] for z in zs]);wt=np.mean([z[m] if m else 1 for z in zs])
   terms.append(wt*f(odd/wt))
  print(j,np.mean(terms),terms)
if __name__=='__main__':main()
