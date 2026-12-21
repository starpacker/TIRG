"""Physical ledger. Discrete startup, continuous startup, stationary continuum remain distinct."""
from pathlib import Path
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_hist_combine'))
from compose import combine,read,F,fmt,ur,m,check
dec=m.dec
def moments():
    p=read('density_hist_extend/checked')
    prior=read('density_hist_combine/movie')['matrix']
    table={c:{}for c in 'AB'}
    for c in 'AB':
        for tag in ('plus','minus'):
            q=p[c][tag]
            f=F(q['actual_fourth'])
            h=F(prior[c][tag]['covariance_debit'])
            assert 0<h<f<F(prior[c][tag]['actual_fourth'])
            table[c][tag]=dict(actual_fourth=fmt(f),matrix_rms=fmt(ur(f-h)),debit=str(h))
    return table
def direction():
    x,y=map(F,read('density_lag_sparse/checked')['static'])
    d=read('density_lag_motion/combined')
    a,b=map(F,read('density_phase_time/checked')['c']['K'])
    u=2*a*(x+F(d['lower']))/10**6
    v=2*b*(y+F(d['upper']))/10**6
    m2=F(read('density_lag_variance/sharper')['M2'])
    assert 0<u<v and u*u<m2
    return dict(H=[dec(u,32,True),dec(v,32)],M2=dec(m2,32),KL=dec(2*u*u/m2,32,True))
def update(d,newB=None):
    m0=d['movie']
    rows=m0['camera_KL_nats']
    if newB:
        assert F(rows['B']['I_0_ss'][0])<=newB
        rows['B']['I_0_ss'][0]=dec(newB,32,True)
    table=json.loads((home.parents[1]/'goal03r4_next/fifth_bounds.json').read_bytes())['joint']
    for c in 'AB':
        assert list(map(F,rows[c]['I_h_start']))==list(map(F,table['channels'][c]['I']))
    newer=read('density_mh_focus/checked')
    assert F(newer['B_lower'])>F(rows['B']['I_h_start'][0])
    rows['B']['I_h_start'][0]=dec(F(newer['B_lower']),32,True)
    for c,row in rows.items():
        for key,first,second in [('initial','I_0_ss','I_0_start'),('direct','I_0_ss','I_h_start'),('step','I_0_start','I_h_start')]:
            l,r=map(F,row[first]);s,t=map(F,row[second])
            row[key]=[dec(l-t,32,True),dec(r-s,32)]
    def contrast(key):return m.ratio(*[list(map(F,rows[c][key]))for c in 'AB'])
    m0['startup']=contrast('I_h_start')
    m0['ss_contrast']=contrast('I_0_ss')
    m0['prior_ss']=read('density_hist_combine/movie')['movie']['ss_contrast']
    m0['startup_risk']=newer['inherited_failure_union']
    assert F(m0['startup']['width_upper'])<F('22.156723185026')
    check(d)
    return d
def main():
    a=direction()
    d=update(combine(F(a['KL']),moments()))
    d['A_signal']=a
    return d
if __name__=='__main__':
    d=main()
    p=home/'movie.json'
    if p.exists():assert d==json.loads(p.read_bytes())
    print(json.dumps(d,indent=1))
