"""Exact quartic equilibrium susceptibility of Gaussian test energy normalization."""
from wick_quartic_neutral_response import *
def main(R):
 M=FieldStrang(R,0.,0.,H).model;opp=M.N-1-np.arange(M.N);cov=1/(M.K+M.m[0])
 @lru_cache(None)
 def wick(m):
    if not m:return {():1.}
    x=m[0];r=m[1:];out=defaultdict(float)
    for t,c in wick(r).items():
        if len(t)<4:out[tuple(sorted((x,)+t))]+=c
    for i,y in enumerate(r):
        if y==opp[x]:
            for t,c in wick(r[:i]+r[i+1:]).items():out[t]+=c*cov[x]
    return out
 def eq(P):
    e=du=0.
    for m,c in P.items():
        for z,v in wick(m).items():
            if not z:e+=c*v
            if len(z)==4 and np.all(M.keys[list(z)].sum(0)==0):du-=c*v*np.prod(cov[list(z)])
    return e,du
 q=json.loads((HERE/f'WICK_QUARTIC_NEUTRAL_RESPONSE_R{R}.json').read_text())['results'];q0=next(r for r in json.loads((HERE/'GAUSSIAN_CAMERA_NEUTRAL_COEFFICIENT.json').read_text())['results']if r['R']==R)
 slopes={};norm={}
 for cam in CAM:
    ids=[M.idx[p]for p in CAM[cam]];num=abs(CLOSURE[cam]);P=defaultdict(float)
    for i in range(3):
        power=num.copy();power[i]-=1
        m=tuple(sorted([p for j in range(3)for _ in range(power[j])for p in (ids[j],int(opp[ids[j]]))]))
        P[m]+=num[i]**2/(2*S[i]**2*np.prod(S**(2*power)))
    Ec,dEc=eq(P);assert abs(Ec-q0[cam][0]['Ec'])<1e-8
    efder=[]
    for i,p in enumerate(ids):
        E,dE=eq({tuple(sorted((p,int(opp[p])))):2/S[i]**4})
        assert abs(E-q0[cam][i]['Ef'])<1e-8
        efder.append(dE/E)
    b=np.array([v['base']for v in q[cam]]);m=np.array([v['mixed']for v in q[cam]])
    a=np.array([v['normal_base']for v in q[cam]]);d=np.array([v['normal_mixed']for v in q[cam]])-.5*a*(dEc/Ec+np.array(efder))
    slopes[cam]=dict(raw=float(b@m/(b@b)),gaussian_fixed_energy=float(a@np.array([v['normal_mixed']for v in q[cam]])/(a@a)),true_passive_energy=float(a@d/(a@a)),closure_energy_derivative=float(dEc/Ec),radial_energy_derivative=efder)
    norm[cam]=dict(Ec=Ec,dEc=dEc)
 o={k:slopes['A'][k]-2*slopes['B'][k]for k in ('raw','gaussian_fixed_energy','true_passive_energy')}
 print(R,slopes,o,flush=True)
 (HERE/f'WICK_QUARTIC_ENERGY_NORMALIZATION_R{R}.json').write_text(json.dumps(dict(scope='formal first equilibrium normalization correction only, not actual active steady moments',slopes=slopes,ratio_susceptibility=o),indent=2)+'\n')
if __name__=='__main__':
 for R in (3,4,5):
    if (HERE/f'WICK_QUARTIC_NEUTRAL_RESPONSE_R{R}.json').exists():main(R)
