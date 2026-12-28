from mh_weak_B_gate_local5_low_product import *
from mh_weak_B_gate_local5_overlap import C
from math import factorial,comb
from collections import Counter
def Pnorm():
 _,P=exact_build();ph=harmonic_wick(P);low={}
 for line in Path('MH_WEAK_B_GATE_QUINTIC_B1_LOW_ALLSRC.txt').read_text().splitlines():
  d,k,c,ab=line.split();t=decode(int(k),int(d));t=tuple(a if a<N else a+N for a in t);low[t]=[float(c),float(ab)]
 for t,c in ph.items():
  v=fl(c);z=low.setdefault(t,[0.,0.]);z[0]+=v;z[1]+=abs(v)
 rows=defaultdict(float)
 for t,(v,a) in low.items():
  ns=sum(i<N for i in t);norm=math.prod(float(srat[i])for i in t)*math.prod(factorial(j)for j in Counter(t).values())
  rows[ns,len(t)-ns]+=(abs(v)+1e-6*a)**2*norm*(1+1e-6)
 pp=json.loads(Path('MH_WEAK_B_GATE_QUINTIC_B1_ALLSRC.json').read_text())
 for r in pp['rows']:
  if r['common']+r['other']==5:rows[r['common'],r['other']]+=r['guarded_display']
 return rows
def run():
 P=Pnorm();ww=json.loads(Path('MH_WEAK_B_GATE_WDIFF_WICK.json').read_text());W={(r['source'],r['noise']):r['guarded_display']for r in ww['rows']}
 result=defaultdict(float)
 for (d,m),wv in W.items():
  for (e,H),pv in P.items():
   for r in range(min(d,e)+1):
    j=d+e-2*r;c=factorial(r)*comb(d,r)*comb(e,r)*math.sqrt(factorial(j)/(factorial(d)*factorial(e)))
    result[m,H,j]+=c*math.sqrt(wv*pv)
 vals=defaultdict(float)
 for (m,H,j),v in result.items():vals[m+H+j]+=v*v
 out=dict(scope='source overlap Gaussian chaos product bound for first-order Wdiff and linear reference P; not actual full remainder',Wnorm=math.sqrt(sum(W.values())),Pnorm=math.sqrt(sum(P.values())),L2_upper_display=math.sqrt(sum(vals.values())),by_degree={j:math.sqrt(v)for j,v in vals.items()})
 print(out);Path('MH_WEAK_B_GATE_WDIFF_B1_OVERLAP.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
