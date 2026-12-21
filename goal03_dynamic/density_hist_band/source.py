"""Rank 1..6 contribution split exactly by the negative rows of H-144."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_six'))
from control6 import Solver,load,old,F,Q,Z,json
def split(m,c,t):
    q=load('density_hist_join/trial')
    trial=q[c][t]
    assert q['keys']==[h.hex()for h in m.columns]
    seq=m.vector(c,t)
    shift,y=m.apply(trial)
    sq=[[0,0]for j in range(7)]
    low={}
    for h,w,(x,r),s in zip(m.rows,m.weights,seq,y,strict=True):
        a=x+s
        i=int(sum(Q[k]for k in h)<72000)
        sq[len(h)][i]+=w*(abs(a)+r+2)**2
        if i:low[h.hex()]=[w,a,r+2]
    assert len(low)==1500
    cost=[[F(v,48*Z**2)for v in row]for row in sq]
    prior=load('density_hist_join/checked')[c][t]
    assert [old.out(sum(row))for row in cost]==prior['low']
    print(c,t,float(sum(v[0]for v in cost)),float(sum(v[1]for v in cost)),flush=True)
    return dict(neg=low,high=str(sum(v[0]for v in cost)),den=Z)
if __name__=='__main__':
    m=Solver()
    data={c:{t:split(m,c,t)for t in ('plus','minus')}for c in 'AB'}
    f=here/'low6.json'
    if f.exists():assert data==json.loads(f.read_bytes())
    elif '--save'in sys.argv:
        with f.open('x')as fp:json.dump(data,fp,separators=(',',':'));fp.write('\n')
