"""Actual fourth moments and HS envelopes after averaging all rotated kernels."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_hs'))
import hs
from hs import F,load,root,out,lower
def energy_curve(row,sigma,energy):
    # Relax to arbitrary zero-momentum tensors with the displayed per-rank upper masses.
    masses=[F(q) for q in row['by_degree']]
    mass=sum(masses[1:]);degree=sum(i*q for i,q in enumerate(masses))
    quota=energy/sigma**2
    # Example saturating mass-only Cauchy with no extra spectral information.
    homogeneous=F('2.974')*degree/mass
    assert homogeneous<quota
    threshold=quota*mass/degree
    return dict(gradient_per_variance=out(quota),zero_mode_energy=out(homogeneous*sigma**2),
                mean_degree=out(degree/mass),mean_q_needed=lower(threshold))
def case(cam):
    sigma=F(load('density_prefix/tail')['sigma'])
    energy=F(load('density_tri_velocity/energy')['energy'])
    rotations=load('density_hist_energy/rotated')[cam]
    rows=load('density_hist_hs/moments')[cam]
    old=load('density_hist_hs/checked')[cam]
    params=hs.all_inputs(cam)
    params['x2']=F(load('density_hist_cov/orbit')['rms'])
    def one(tag,prior):
        v=rows[tag].copy();r=rotations[tag]
        original=F(v['eighth'])
        assert original==16*F(r['origin']) and F(r['orbit'][3])==F(r['origin'])
        assert 0<=sum(map(F,r['orbit']))/24-F(r['mean'])+F(1,10**18)<F(2,10**18)
        c=16*F(r['mean'])
        assert c<original
        v['eighth']=str(c)
        info,lam=F(old[prior]['entropy']),F(old[prior]['lam'])
        price,detail=hs.price(v,sigma,lam,info,8)
        assert price<F(old[prior]['matrix_rms'])
        b=F(v['fourth'])
        assert (1+sigma**2)*b*b<=c
        fourth=b+sigma*root(c-b*b)
        return price,dict(**detail,rotated_norm2=out(c),actual_fourth=out(fourth),
                          actual_norm4sq=out(root(fourth)),spectrum=energy_curve(r,sigma,energy))
    P,positive=one('plus','P')
    N,negative=one('minus','N')
    z=hs.refine(**{**params,'P':P,'N':N})
    cuts=load('density_prefix_cut/checked')
    v=F(z['four_JS_rate'])
    total,cut=min((params['T']*(v/(1-F(a))+F(t)),a)for a,t in cuts['rates'].items())
    return dict(**z,P=positive,N=negative,KL=out(total),cut=cut)
if __name__=='__main__':
    result={cam:case(cam)for cam in 'AB'}
    file=here/'checked.json'
    if '--write'in sys.argv:
        with file.open('x',encoding='ascii')as f:json.dump(result,f,indent=2);f.write('\n')
    else:assert json.loads(file.read_bytes())==result
    print(json.dumps(result,indent=2))
