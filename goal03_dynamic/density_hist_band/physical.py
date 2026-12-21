from pathlib import Path
import sys,json
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hist_join'))
import movie6
def combined(name):
    d=movie6.physical(name)
    d['movie']['prior_ss']=movie6.j.read('density_hist_join/movie')['movie']['ss_contrast']
    return d
if __name__=='__main__':
    d=combined('density_hist_band/checked')
    print(d['movie']['ss_contrast'])
    for k,p in d['movie']['fees'].items():
        print(k,p['best'],p['KL_upper'],p['necessary_restarts_20pct'])
    f=base/'movie.json'
    if f.is_file():assert d==json.loads(f.read_bytes())
    elif '--save'in sys.argv:
        with f.open('x')as t:json.dump(d,t,indent=1);t.write('\n')
