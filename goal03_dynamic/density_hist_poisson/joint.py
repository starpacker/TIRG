"""Evaluate the two physical history costs and KL transformation, then cross-check."""
from pathlib import Path
import sys,json
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_fisher_p'))
import combine
from combine import b,audit,read,F
def price(source):
    prior=b.read
    record=audit.read
    def rep(key):
        if key=='density_hist_scale/scale':return source
        if key=='density_hist_scale/movie':return prior('density_fisher_p/checked')|dict(candidates=dict(norm=combine.norms()))
        return prior(key)
    b.read=rep
    try:
        d=b.result()
        audit.read=lambda k:d if k=='fisher_cost/balanced' else rep('density_'+k)
        d['check']=audit.main()
    finally:b.read=prior;audit.read=record
    old=read('fisher_p/checked')
    for c in 'AB':
        st=d['movie']['camera_KL_nats'][c];base=old['movie']['camera_KL_nats'][c]
        assert st['I_h_start']==base['I_h_start'] and st['I_0_start']==base['I_0_start']
        assert F(st['I_0_ss'][1])<F(base['I_0_ss'][1])
    return d
if __name__=='__main__':
    root=Path(sys.argv[1])if len(sys.argv)>1 else folder
    d=price(json.loads((root/'checked.json').read_bytes()))
    print(d['check'])
    f=root/'movie.json'
    if f.exists():assert d==json.loads(f.read_bytes())
    else:
        with f.open('x')as fp:json.dump(d,fp,indent=1)
