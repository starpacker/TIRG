"""Reprice the fixed 7959-column tests with the improved Gram sums, HS debits and log tails."""
from pathlib import Path
import sys,json
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hist_radius'))
import joint as j
from joint import b,m,read,F
from budget import fmt,ur
def matrix(source=None):
    gram=source or read('density_hist_gram/checked4')
    prev=read('density_hist_band/checked')
    debit=read('density_hist_static/checked')
    d=F('.357')*144-F('43.27802432937124')
    out={k:{}for k in 'AB'}
    for k in 'AB':
        for t in ('plus','minus'):
            r=prev[k][t]
            # The old high sum is displayed upwards per rank on a 10^-24 grid.
            hi=sum(F(r['high'][str(n)])-F(1,10**24)for n in range(8,13))
            v=F(gram[k][t]['high_total'])
            assert 0<=v<hi
            tau=F(r['ridge'])
            fourth=F(r['actual_fourth'])-(hi-v)*tau/(4*d)
            h=F(debit[k][t]['debit'])
            assert 0<h<fourth
            out[k][t]=dict(old_high_lower=str(hi),high_upper=fmt(v),actual_fourth=fmt(fourth),
                      covariance_debit=str(h),matrix_rms=fmt(ur(fourth-h)))
    return out
def curves():
    return {t:dict(J=z['JS_factor'],tail_rate=z['tail_rate'])for t,z in read('density_tail_visible/checked').items()if t!='residual'}
def combine(kl,mat,lag=None):
    original=b.read,m.read
    norm=read('density_history_shell/joint')['norm']
    def source(k):
        if k=='@matrix':return mat
        if k=='density_history_shell/joint':return history
        if k=='density_odd_audit/checked':return {'1':{'alt_A_upper':lag or read('density_lag_lift/checked')['A_upper']}}
        if k=='density_tail_transport/checked':return curves()
        r=read(k)
        if k=='density_hodge_product/movie':
            a=r['camera_KL_nats']['A']
            assert F(a['I_0_ss'][0])<=kl
            a['I_0_ss'][0]=m.dec(kl,32,True)
            for tag,key in [('initial','I_0_start'),('direct','I_h_start')]:
                a[tag][0]=m.dec(kl-F(a[key][1]),32,True)
        return r
    try:
        b.read=m.read=source
        history=dict(norm=norm,result={c:b.one(c,norm,'@matrix')for c in 'AB'})
        data=m.total()
    finally:b.read,m.read=original
    data['prior_ss']=read('density_hist_band/movie')['movie']['ss_contrast']
    return dict(matrix=mat,candidates=history,movie=data)
def check(d):
    sys.path.insert(0,str(base.parent/'density_history_shell'))
    import verify as v
    assert Path(v.__file__).parent.name=='density_history_shell'
    old=v.read
    v.read=lambda k:curves()if k=='density_tail_transport/checked'else old(k)
    try:j.verify(d)
    finally:v.read=old
    for c,r in d['movie']['camera_KL_nats'].items():
        for tag,a,b0 in [('initial','I_0_ss','I_0_start'),('direct','I_0_ss','I_h_start'),('step','I_0_start','I_h_start')]:
            assert F(r[tag][0])<=F(r[a][0])-F(r[b0][1])
            assert F(r[tag][1])>=F(r[a][1])-F(r[b0][0])
def result():
    v=read('density_lag_sparse/checked')
    h=F(v['H'][0])
    m2=F(read('density_phase_movie/latest')['second'])
    assert h>0 and m2>0
    d=combine(2*h*h/m2,matrix())
    d['A_lower']=dict(mean_lower=str(h),second_upper=str(m2),KL=d['movie']['camera_KL_nats']['A']['I_0_ss'][0])
    check(d)
    return d
if __name__=='__main__':
    d=result()
    f=base/'movie.json'
    if f.is_file():assert d==json.loads(f.read_bytes())
    print(json.dumps(d,indent=1))
