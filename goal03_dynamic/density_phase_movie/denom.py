"""Independent expansions, original five-frame A sensor. No sampled observations."""
from pathlib import Path
import sys,json,runpy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_odd_kl'))
import denominator as d
from fractions import Fraction as F
def words(links):
    w={}
    for a in links:
        w[a,a+1,a,a]=F(1,len(links))
        w[a+1,a,a+1,a+1]=F(-1,len(links))
    assert len(w)==len(links)*2 and all(w[4-i,4-j,4-l,4-k]==-v for (i,j,k,l),v in w.items())
    return w
def run():
    alt=runpy.run_path(str(here.parent/'density_odd_kl/verify.py'))
    old=d.coef
    ans={}
    for key,links in [('inside',[1,2]),('outside',[0,3]),('all',[0,1,2,3])]:
        W=words(links)
        try:
            d.coef=lambda:W
            q=d.run()
        finally:d.coef=old
        other=alt['contraction'](W)
        assert other=={k:v[0]for k,v in d.expand(W,d.exposure()[1],d.exposure()[0]).items()}
        del q['KL_per_micro_squared']
        q['equal_groups']=len(other)
        ans[key]=q
    return json.loads(json.dumps(ans))
if __name__=='__main__':
    a=run()
    if (here/'second.json').exists():assert a==json.loads((here/'second.json').read_bytes())
    print(json.dumps(a,indent=1))
