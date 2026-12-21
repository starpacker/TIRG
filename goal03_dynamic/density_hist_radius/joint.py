"""Reuse one history calculation at the new generator-certified moment bounds."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_history_shell'))
import movie as m,budget as b
from budget import F,read
def evaluate(tag,lag=None):
    saved=b.read,m.read
    norm=read('density_history_shell/joint')['norm']
    def source(k):
        if k=='@new':return read(tag)
        if k=='density_history_shell/joint':return fees
        if k=='density_odd_audit/checked'and lag:return {'1':{'alt_A_upper':lag}}
        return read(k)
    try:
        b.read=m.read=source
        fees=dict(norm=norm,result={c:b.one(c,norm,'@new')for c in 'AB'})
        movie=m.total()
        movie['prior_ss']=read('density_history_shell/movie')['ss_contrast']
        return dict(price=tag,candidates=fees,movie=movie)
    finally:b.read,m.read=saved
def verify(data):
    sys.path.insert(0,str(here.parent/'density_history_shell'))
    import verify as v
    assert Path(v.__file__).parent.name=='density_history_shell'
    # For a chosen alpha, absorb the polynomial into 2p
    # and replace L by (1-alpha)L. Then the alpha=0 cross-check applies.
    import copy
    r=v.read
    total=data['movie']
    for c in 'AB':
        row=copy.deepcopy(data['candidates']['result'][c])
        n=data['candidates']['norm'].copy()
        w=F(row['best']['alpha'])
        assert 0<=w<=1
        n['P4']=b.fmt(F(n['P4'])+w*F(n['Q4'])/2,36)
        n['Q2']=b.fmt((1-w)*F(n['Q2']),36)
        row['best']['alpha']='0'
        v.read=lambda s:dict(norm=n)if s=='density_history_shell/joint'else r(s)
        try:v.prices(total['fees'][c],row,c)
        finally:v.read=r
    A,B=[list(map(v.D,total['camera_KL_nats'][k]['I_0_ss']))for k in 'AB']
    lo,hi=map(v.D,total['ss_contrast']['R'])
    assert lo<(A[0]/B[1]**2).ln()<(A[1]/B[0]**2).ln()<hi
    assert v.D(total['ss_contrast']['width_upper'])>=(A[1]/A[0]*(B[1]/B[0])**2).ln()
def check(tag):
    data=evaluate('density_hist_radius/price'+tag)
    verify(data)
    print([x['I_0_ss']for x in data['movie']['camera_KL_nats'].values()],data['movie']['ss_contrast'])
    p=here/('joint'+tag+'.json')
    if p.is_file():assert json.loads(p.read_bytes())==data
    elif '--save'in sys.argv:
        with p.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
if __name__=='__main__':check(sys.argv[1])
