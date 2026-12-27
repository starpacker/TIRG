"""Exact re-partition of previously frozen nominal Gaussian reference Wick tensor.
Not a new actual physical coefficient or KL bound.
"""
import sys,json
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
p=here.parents[1]/'density_filter_movie'
if not p.exists():p=Path('/tmp/tirg-active/goal03_dynamic/density_filter_movie')
sys.path.insert(0,str(p));import score as S
shared={(1,0,0),(-1,0,0),(-1,-1,0),(1,1,0)}
def run():
    checked=json.loads((p/'checked.json').read_text());out=[]
    for c in 'AB':
        blocks=S.tensors(c);s={'shared_prefix':F(0),'neutral_high_increment':F(0),'closure':F(0)}
        for W,(a,b,m)in blocks.items():
            k='shared_prefix' if all(z in shared for z in W)else 'neutral_high_increment' if len(W)==4 and S.neg(W[0]) in W else 'closure'
            s[k]+=S.evaluate(W,a+b,m)/2
        total=sum(s.values());lo,hi=map(F,checked[c]['four_JS_and_KL']);assert lo<=total<=hi
        if c=='B':assert s['shared_prefix']==s['neutral_high_increment']==0
        out.append(dict(camera=c,order=checked[c]['order'],component_display={k:float(v)for k,v in s.items()},component_fraction={k:float(v/total)for k,v in s.items()},exact_total_display=float(total),partition_blocks=len(blocks)))
    o=dict(scope='repartition frozen nominal Gaussian reference Wick tensor only; not actual physical KL, weak response or Gate D',rows=out)
    (here/'original_reference_closure_partition.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
if __name__=='__main__':run()
