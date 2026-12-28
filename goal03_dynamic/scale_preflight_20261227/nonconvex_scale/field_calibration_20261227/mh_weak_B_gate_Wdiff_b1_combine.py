from mh_weak_B_gate_Wdiff_b1_overlap import *
def run():
 P=Pnorm();ww=json.loads(Path('MH_WEAK_B_GATE_WDIFF_WICK.json').read_text());W={(r['source'],r['noise']):r['guarded_display']for r in ww['rows']}
 low=json.loads(Path('MH_WEAK_B_GATE_WDIFF_B1_LOW_PRODUCT.json').read_text());cross=json.loads(Path('MH_WEAK_B_GATE_WDIFF_HIGH_CROSS.json').read_text())
 # Low-Low exact; high W (d+m=5) times low P cross r>=1 exact.
 # For no-contraction and P degree5 leave orthogonal product formula.
 z0=defaultdict(float);zh=defaultdict(float)
 for (d,m),wv in W.items():
  for (e,H),pv in P.items():
   if d+m<5 and e+H<5:continue
   if d+m==5 and e+H<5:
    z0[m,H,d+e]+=math.sqrt(comb(d+e,d)*wv*pv)
    continue
   for r in range(min(d,e)+1):
    j=d+e-2*r;c=factorial(r)*comb(d,r)*comb(e,r)*math.sqrt(factorial(j)/(factorial(d)*factorial(e)));zh[m,H,j]+=c*math.sqrt(wv*pv)
 vals0=defaultdict(float);valsh=defaultdict(float)
 for (m,H,j),v in z0.items():vals0[m+H+j]+=v*v
 for (m,H,j),v in zh.items():valsh[m+H+j]+=v*v
 cv={r['degree']:r['guarded_display']for r in cross['rows']}
 out={}
 for j in range(0,11,2):
  l=math.sqrt(low['chaoses'].get(str(j),{}).get('upper',0));c=math.sqrt(cv.get(j,0));z=math.sqrt(vals0[j]);u=math.sqrt(valsh[j]);out[str(j)]=dict(low=l,cross=c,no_cross=z,remaining_overlap=u,sum=l+c+z+u)
 res=dict(scope='first-order W mean shift against linear reference incl quintic B1; exact selected cross terms, guarded diagnostic; actual W second shift and P perturbation not included',degree_rows=out,L2_upper_display=math.sqrt(sum(v['sum']**2 for v in out.values())))
 print(res);Path('MH_WEAK_B_GATE_WDIFF_B1_COMBINED.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':run()
