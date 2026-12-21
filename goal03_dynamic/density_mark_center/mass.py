"""Shrink the density standard deviation independently by retaining a mass cost."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_adjoint4'))
import certificate as ce
from certificate import read,up,root,T,F,json
k=F('.357')
alpha=(1-ce.eta)/k-1
d=144*k-ce.b
assert 0<alpha<F(1,4) and d>0
def collect(space):
    old_cert=read('density_adjoint4/fixed')
    h,g,l,a,w=ce.low()
    old=(ce.k,ce.metric)
    ce.k=k
    ce.metric=lambda lam,x=alpha:old[1](lam,x)
    try:
        source=[x+2*d*y for x,y in zip(l,a)]
        source[0]=F('-.55')
        vals,row=ce.small(h,source,a,w)
        assert up(root(row['mass2']-1))==old_cert['sigma']
        with ce.native('integer.c')as api:
            raw=ce.setup(api,h,g,vals)
            for degree in (6,7,8):
                for i,r,s in old_cert['hist'][str(degree)]:
                    assert 0<=r<=s
                    dd=ce.metric(F(degree*1487,500)+9*i)
                    row[degree,'shifted']+=F(r if dd<0 else s,T*T)/dd
            signed=ce.cross(api,space)
    finally:ce.k,ce.metric=old
    info={str(j):up(row[j,'shifted'])for j in range(9)}
    q0=sum(row[j,'shifted']for j in range(9))
    return dict(k=str(k),alpha=str(alpha),d=str(d),constant=str(source[0]),sigma_g2=up(row['mass2']-1),table=info,direct=up(q0),**signed)
if __name__=='__main__':
    assert ce.b==F(read('density_compensate/energy')['b'])and ce.eta==F(read('density_compensate/energy')['eta'])
    result=collect(Path(sys.argv[1]))
    print({t:result[t]for t in ['k','alpha','d','constant','sigma_g2','direct']})
    if '--store'in sys.argv:
        with (here/'mass.json').open('x',encoding='ascii')as f:json.dump(result,f,separators=(',',':'));f.write('\n')
    else:assert result==read('density_mark_center/mass')
