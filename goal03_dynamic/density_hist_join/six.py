"""Variance-minimizing trial about the signed four-chaos center, through rank six."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_six'))
from control6 import *
def pick(m,cam,tag,data,saved):
    if saved:
        assert saved['keys']==[h.hex()for h in m.columns]
        return saved[cam][tag]
    keys,den,C,ptr,I,J=m.low
    if m.fit_table is None:
        mat=csc_matrix((np.array([v/den for v in C])[J],I,ptr),shape=(len(keys),len(m.columns)))
        w=np.sqrt(np.array(m.weights)/48)
        K=vstack([mat[1:],m.G*(-1./6)],format='csc')
        K=K.multiply((w*np.array([y/Y for y in m.white]))[:,None]).tocsc()
        R=(K.T@K).toarray()
        m.fit_table=K,w,R
    K,w,R=m.fit_table
    y=w*np.array([x/Z for x,r in data])
    a=chol(R,-(K.T@y),assume_a='pos')
    return [round(float(v)*grid)for v in a]
def run(m,cam,tag,saved):
    data=m.vector(cam,tag)
    trial=pick(m,cam,tag,data,saved)
    shift,added=m.apply(trial)
    gaps=[0]*7
    denom=48*Z*Z
    g={bytes.fromhex(h):round(v*10**12)for h,_,v in load('density_adjoint4/g')}
    center=F(load('density_hist_hs/moments')[cam][tag]['fourth'])+shift
    x1=x2=0
    for (x,t),w,h,y,n in zip(data,m.weights,m.rows,m.white,added,strict=True):
        gaps[len(h)]+=w*(abs(x+n)+t+2)**2
        if len(h)<=4:
            x1+=(x+n)*g[h]*y
            x2+=((abs(x+n))+(t+2)*(y+1))*abs(g[h])
    center+=F(x1,Z*10**12*Y)
    width=F(x2,Z*10**12*Y)
    v=[F(k,denom)for k in gaps]
    tail=[16*F(p)for p in load('density_hist_energy/rotated')[cam][tag]['by_degree'][7:]]
    sig=F(load('density_hist_radius/357')['error'])
    cost=sig*old.root(sum(v+tail))
    value=center+width+cost
    alt=F(load('density_hist_six/checked')[cam][tag]['actual_fourth'])
    assert value<alt
    assert width<F(1,10**5)
    return trial,dict(center=old.out(center),width=old.out(width),error=old.out(cost),
        actual_fourth=old.out(value),matrix_rms=old.out(old.root(value)),
        low=[old.out(x)for x in v],tail=[old.out(x)for x in tail])
def main():
    p=here/'trial.json'
    saved=json.loads(p.read_bytes())if p.exists()else None
    m=Solver()
    trial={'keys':[h.hex()for h in m.columns]}
    d={}
    for cam in 'AB':
        d[cam]={};trial[cam]={}
        for tag in ('plus','minus'):
            trial[cam][tag],s=run(m,cam,tag,saved)
            d[cam][tag]=s
            print(cam,tag,s['center'],s['actual_fourth'],s['matrix_rms'],flush=True)
    for name,x in [('trial',trial),('checked',d)]:
        p=here/(name+'.json')
        if p.is_file():assert json.loads(p.read_bytes())==x
        elif '--save'in sys.argv:
            with p.open('x')as f:json.dump(x,f,indent=1);f.write('\n')
if __name__=='__main__':main()
