"""A stationary phase signal, four exposed intervals and the current joint evidence."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_stationary'))
from assemble import dec,ratio,readfile
def calculate():
    old=readfile('density_movie_sector/result')
    hl,hu=map(F,readfile('density_phase_lag/checked')['H'])
    assert 0<hl<hu
    table=readfile('density_phase_movie/second')
    ref=F(table['all']['M2'])
    assert ref>hu**2 and table['all']['equal_groups']==340
    bound=F(readfile('density_phase_variance/checked')['all']['M2'])
    assert hu**2<bound<ref
    simple=F(dec(2*hl**2/ref,32,True))
    q=F(dec(2*hl**2/bound,32,True))
    a,b=[list(map(F,old['stationary'][v]['stationary']))for v in 'AB']
    before=a[0];assert before<q<a[1]
    a[0]=q
    report=readfile('density_stationary/checked')
    sources=report['camera_KL_nats']
    def display(v):return [dec(v[0],32,True),dec(v[1],32)]
    item={}
    for cam,ss in zip('AB',(a,b)):
        continuous=list(map(F,sources[cam]['I_0_start']))
        discrete=list(map(F,sources[cam]['I_h_start']))
        def diff(y,z):return display([y[0]-z[1],y[1]-z[0]])
        item[cam]=dict(I_0_ss=display(ss),I_0_start=display(continuous),I_h_start=display(discrete),
            step=diff(continuous,discrete),initial=diff(ss,continuous),direct=diff(ss,discrete))
    return dict(scope='conditional stationary g=.02, original A and B, five frames, h=.004, nats',
       mean=display([hl,hu]),second=dec(bound,30),auxiliary_second=dec(ref,30),auxiliary_KL=dec(simple,32,True),old_A_lower=dec(before,30,True),
       new_A_lower=dec(q,32,True),gain_lower=dec(q/before,9,True),
       camera_KL_nats=item,ss_contrast=ratio(a,b),previous=old['ss_contrast'],startup=old['startup'],
       risk_with_comparisons=old['risk_with_comparisons'],new_draws=0,
       gate_D=False,confirmation=False,reopen=False,status='INCONCLUSIVE')
if __name__=='__main__':
    obj=calculate()
    if (home/'latest.json').exists():assert json.loads((home/'latest.json').read_bytes())==obj
    assert obj['auxiliary_KL']==readfile('density_phase_movie/checked')['new_A_lower']
    print(json.dumps(obj,indent=1))
