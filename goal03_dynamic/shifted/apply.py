"""Apply new shell, force, score, displacement prices to the original marked times."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/k) for k in ('strong_angular','strong_score')]
import angles
import units as u
assert __debug__
b=u.b
mm=b.mm
load=u.load

def run():
    mm.angle=angles.slot_angle
    assert not mm.item.cache_info().currsize
    raw=mm.run()
    for i,k in enumerate(mm.K):raw[k]['2']=[mm.weighted(i,2,j) for j in range(5)]
    memo=load('burn_stein/burn_prices')
    for k,r in raw.items():
        for p,v in r.items():
            tab=memo['moments'][str(k)][str(p)]
            tab[:]=[str(min(F(a),F(z))) for a,z in zip(tab,v,strict=True)]
    source=load('strong_score/source')
    force=load('strong_score/force')
    for tag,t in load('strong_angular/source').items():
        source['values'][tag]['velocity2']=str(min(F(t['old']),F(t['velocity_new'])))
    for k,t in load('strong_angular/force').items():
        force['rms'][k]=[str(min(F(a),F(z))) for a,z in zip(t['old_rms'],t['rms'],strict=True)]
        force['high'][k]['4'][1]=str(min(F(t['power4']),F(t['old4'])))
    old=load('strong_score/units')
    levels=source['Dminus2']=old['Dminus2']
    for tag,t in [*load('shifted/checked').items(),*load('shifted/split_checked').items()]:
        k,j=map(int,tag.split('_'))
        i='adc'[mm.K.index(k)]
        levels[i][j]=str(min(F(t['bound']),F(levels[i][j])))
    tables={'strong_score/source':source,'strong_score/force':force,'burn_stein/burn_prices':memo}
    u.load=lambda k:tables[k] if k in tables else load(k)
    data=u.run()
    for row,past in zip(data['pairs'],old['pairs'],strict=True):
        for t in row:row[t]=u.out(min(F(row[t]),F(past[t])))
    for k,row in data['labels'].items():
        for t in ('early','late'):row[t]=u.out(min(F(row[t]),F(old['labels'][k][t])))
    data['moments']=memo['moments']
    return data
if __name__=='__main__':print(json.dumps(run(),indent=1))
