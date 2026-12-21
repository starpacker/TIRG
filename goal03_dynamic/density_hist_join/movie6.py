"""Compose the six-rank prices, original-lag certificate and tail bounds."""
from pathlib import Path
import sys,json
base6=Path(__file__).resolve().parent
sys.path.insert(0,str(base6.parent/'density_hist_radius'))
import joint as j
def physical(key,lag='density_lag_lift/checked'):
    d=j.evaluate(key,j.read(lag)['A_upper'])
    j.verify(d)
    p=d['movie']
    assert j.F(p['h004_B_over_A_lower'])>j.F('5.37153949')
    assert p['ss_contrast']['width_upper']
    p['prior_ss']=j.read('density_hist_radius/joint357')['movie']['ss_contrast']
    return d
if __name__=='__main__':
    d=physical('density_hist_join/checked')
    print(d['movie']['ss_contrast'],[(x['KL_upper'],x['necessary_restarts_20pct'])for x in d['movie']['fees'].values()])
    f=base6/'movie.json'
    if f.is_file():assert d==json.loads(f.read_bytes())
    elif '--save'in sys.argv:
        with f.open('x')as t:json.dump(d,t,indent=1);t.write('\n')
