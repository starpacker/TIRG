from mh_weak_B_gate_Wdiff_overlap import *
def run():
 P=Pnorm();ww=json.loads(Path('MH_WEAK_B_GATE_WDIFF_WICK.json').read_text());W={(r['source'],r['noise']):r['guarded_display']for r in ww['rows']}
 low=json.loads(Path('MH_WEAK_B_GATE_WDIFF_LOW_PRODUCT.json').read_text())
 result=defaultdict(float)
 for (d,m),wv in W.items():
  for (e,H),pv in P.items():
   if d+m<5 and e+H<5:continue
   for r in range(min(d,e)+1):
    j=d+e-2*r;c=factorial(r)*comb(d,r)*comb(e,r)*math.sqrt(factorial(j)/(factorial(d)*factorial(e)))
    result[m,H,j]+=c*math.sqrt(wv*pv)
 vals=defaultdict(float)
 for (m,H,j),v in result.items():vals[m+H+j]+=v*v
 out={str(j):math.sqrt(vals[j])+math.sqrt(low['chaoses'].get(str(j),{}).get('upper',0)) for j in range(0,11,2)}
 res=dict(scope='first-order W mean correction guarded algebraic display; second-order W shift and actual P difference not paid',by_degree=out,L2_upper_display=math.sqrt(sum(v*v for v in out.values())))
 print(res);Path('MH_WEAK_B_GATE_WDIFF_COMBINED.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':run()
