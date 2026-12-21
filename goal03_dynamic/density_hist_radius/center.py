"""Charge the complete signed drift moment against r-g, with μLψ=0."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_control'))
import control as c
from control import F,root,white,np,load,out,cache
g={bytes.fromhex(h):F(round(t*10**12),10**12) for h,_,t in load('density_adjoint4/g')}
@cache
def r_g(h,w):
    # <g, orbit average of whitened Wick word>_gamma.
    z=g.get(h,0)
    if not z:return F(),F()
    a=root(white(h))
    return a*z,F(abs(z),10**30)
def select(data,columns):
    A=np.zeros((len(data),len(columns)))
    for j,cc in enumerate(columns.values()):
        A[:,j]=[float(cc[h])for h,w,x,r in data]
    A*=np.array([float(w*white(h))**.5 for h,w,x,r in data])[:,None]
    y=np.array([float(x)*float(w)**.5 for h,w,x,r in data])
    v=np.linalg.solve(A.T@A,-A.T@y)
    return {h:round(float(t)*10**15)for h,t in zip(columns,v)}
def check(data,columns,proposal):
    shift,ys=c.cert(data,columns,proposal)
    point=shift
    rad=F()
    norm={}
    for (h,w,x,r),(n,w1,x1,r1,z,e,_)in zip(data,ys,strict=True):
        assert (len(h),w,x,r)==(n,w1,x1,r1)
        m,t=r_g(h,w)
        point+=(x+z)*m
        rad+=(abs(x+z)+r+e)*t+(r+e)*abs(m)
        norm[n]=norm.get(n,F())+w*(abs(x+z)+r+e)**2
    return point,rad,norm
def one(cam,tag,epsilon,prior=None):
    data=c.inputs(cam,tag,5)
    columns=c.columns(3)
    proposal={bytes.fromhex(h):v for h,v in prior['trial'].items()}if prior else select(data,columns)
    assert set(proposal)==set(columns)
    p,r,y=check(data,columns,proposal)
    b=F(load('density_hist_hs/moments')[cam][tag]['fourth'])
    h=16*sum(map(F,load('density_hist_energy/rotated')[cam][tag]['by_degree'][6:]))
    err=epsilon*root(h+sum(y.values()))
    value=b+p+r+err
    return dict(high=out(h),low=[out(y[i])for i in sorted(y)],center=out(b+p),width=out(r),
                error=out(err),actual_fourth=out(value),matrix_rms=out(root(value)),
                trial={h.hex():v for h,v in proposal.items()})
def main(tag):
    path=here/('price'+tag+'.json')
    old=json.loads(path.read_bytes())if path.is_file()else None
    e=F(load('density_hist_radius/'+tag)['error'])
    d={cam:{j:one(cam,j,e,old[cam][j]if old else None)for j in ('plus','minus')}for cam in 'AB'}
    for k,v in d.items():print(k,[(a['center'],a['error'],a['matrix_rms'])for a in v.values()])
    if old:assert old==d
    elif '--save'in sys.argv:
        with path.open('x')as f:json.dump(d,f,indent=1);f.write('\n')
if __name__=='__main__':main(sys.argv[1])
