"""From the signed row prices and finite lag witnesses to KL, with all three laws."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_extend'))
from movies import moments,direction,combine,update,read,F,fmt,ur
def joint():
    table=moments()
    data=read('density_hist_scale/scale')
    for c in 'AB':
        for tag in ('plus','minus'):
            h=table[c][tag]
            f=F(data[c][tag]['actual_fourth'])
            debit=F(h['debit'])
            assert 0<debit<f<F(h['actual_fourth'])
            h.update(actual_fourth=fmt(f),matrix_rms=fmt(ur(f-debit)))
    a=direction()
    b=read('density_tri_sharp/bound')
    z=(F(b['lower_micro_over_h'])/(250*10**6))**2/F(b['M2'])
    assert F(b['KL_lower'])<2*sum(z**i/(2*i-1)for i in range(1,6))
    d=update(combine(F(a['KL']),table),F(b['KL_lower']))
    d['A_signal']=a
    d['B_signal']=b
    d['movie']['prior_ss']=read('density_hist_extend/movie')['movie']['ss_contrast']
    return d
if __name__=='__main__':
    d=joint()
    path=here/'movie.json'
    if path.is_file():assert json.loads(path.read_bytes())==d
    print(json.dumps(d,indent=1))
