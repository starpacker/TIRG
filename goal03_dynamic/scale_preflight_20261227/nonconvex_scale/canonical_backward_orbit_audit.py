"""Replay nontrivial spatial orbit cases against explicit 48 rotations, independent Wick formula."""
from certify_quartic_dual_sparse import exact_C,D
from physical_quartic_batch_tangent import M,K,N
from fractions import Fraction as F
from itertools import product,permutations
from collections import defaultdict,Counter
from math import factorial,prod,exp
from pathlib import Path
import json,subprocess,numpy as np
here=Path(__file__).resolve().parent
def run():
 qnew=[F(int(k))+F(3,2)for k in K];vnew=[1/q for q in qnew];kk=np.array(M.keys);rows=[]
 s=(here/'canonical_backward_interval_0.0130000_0.0130000.dat').read_text().splitlines();head=s[:1+1+123*(1+4+16)];head[0]='1 0.013 0.013'
 def ns(A):return sum(a*a*prod(float(vnew[i])for i in w)*prod(factorial(n)for n in Counter(w).values())for w,a in A.items())
 for name,word,past in [('nontrivial',(24,98),None),('past_nontrivial',(24,),98),('uniform_past',(61,),61)]:
    P=exact_C(word,qnew,vnew,F(1487,500));A=defaultdict(float);B=defaultdict(lambda:defaultdict(float))
    for p in permutations(range(3)):
       for s in product([-1,1],repeat=3):
          rot=[M.idx[tuple(k)]for k in kk[:,p]*s]
          for w,(l,h) in P.items():
             z=tuple(sorted(rot[x]for x in w));c=(l+h)/(2*D*48)
             if past is None:A[z]+=c
             else:
                i=rot[past];aa=exp(-float(qnew[i])*.013);B[i][z]+=c;A[tuple(sorted(z+(i,)))]+=c*aa
                for j,k in enumerate(z):
                   if i+k==N-1:A[z[:j]+z[j+1:]]+=c*aa*float(vnew[i])
    norm=ns(A)+sum(float(vnew[i])*(1-exp(-2*float(qnew[i])*.013))*ns(z)for i,z in B.items())
    f=here/f'canonical_orbit_unit_{name}.dat';r='0 1' if past is None else f'1 1 0 {past}'
    f.write_text('\n'.join(head+[r,' '.join(map(str,[len(word),2**62,2**62,*word]))])+'\n')
    o=json.loads(subprocess.run([str(here/'canonical_backward_interval_orbit'),str(f)],text=True,capture_output=True,check=True).stdout);u=o['real_square_hi']
    assert u>=norm-1e-15 and u-norm<1e-10
    rows.append(dict(name=name,independent_full_rotation_numeric=norm,compact_interval_upper=u,difference=u-norm,orbit_mass_words=o['mass_words']))
 out=dict(scope='three independent explicit rotation/conditional Wick numerical replay checks of outward orbit method',rows=rows)
 (here/'canonical_backward_orbit_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
