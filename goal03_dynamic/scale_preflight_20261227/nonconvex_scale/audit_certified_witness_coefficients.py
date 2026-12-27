"""Independent all-reference-coefficient replay (floating vs exact interval source)."""
import numpy as np,json
from pathlib import Path
from certify_fixed_witness_psi1_spill import make_psi
from certify_fixed_witness_linear_fee import build_M0,G
# Independent previous floating implementations
from fixed_witness_ou_second_operator import Duhamel,RefChain,build_active,Bact,rate
from fixed_witness_wick_resolvent import build
from collections import defaultdict
def chk(P,Q):
    m=0.;outside=0.;n=0
    for k in set(P)|set(Q):
        a,b=P.get(k,(0,0));x=float(Q.get(k,0.));m=max(m,abs(x-(a+b)/(2*G)));outside=max(outside,a/G-x,x-b/G);n+=1
    print("audit",n,m,outside,flush=True);assert m<1e-12 and outside<1e-12
    return dict(n=n,max_midpoint_difference=m,max_float_outside_interval=outside)
if __name__=='__main__':
    chi,M=build_M0();P,const=make_psi();W=Duhamel(RefChain(.001));a=defaultdict(float,build_active(W))
    for d in W.terms:
        w=tuple(sorted(map(int,d['ix'][0])));co=d['c4']/rate(w)
        for v,z in Bact(w):a[v]+=co*z
    U,CG,psi=build(W);res=dict(scope='independent analytic coefficient replay, exact grid intervals vs prior floating formulas',M0=chk(M,a),psi1=chk(P,psi),chi=chk(chi,{w:v/rate(w)for w,v in a.items()}),constant_interval=list(const))
    Path(__file__).with_suffix('.json').write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
