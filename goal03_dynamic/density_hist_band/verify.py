"""Rational certificate for individual negative-band trials and the physical fourth moments."""
from cone import *
def row(meta,neg,edges,action,cam,tag,source=None):
    f=meta['y'];x=meta['x'];t=meta['tau']
    assert len(f)==len(neg)and len(x)==len(action)==7959 and t>0
    assert all(type(y)is int and abs(y)<9*X for y in f+x+[t])
    tau=F(t,D)
    rhs,gap=(a.copy()for a in reference())
    for i,j,b in edges:
        y=f[int(i)]
        rhs[j]+=D*y*int(b)
        gap[j]+=D*abs(y)
    assert D**2%X==0
    defect=ur(F(sum((abs(p-(D**2//X)*v)+e)**2 for p,e,v in zip(rhs,gap,action)),(P*D**2)**2))
    quad=F(sum(a*b for a,b in zip(x,action)),P*X**2)
    assert quad>0
    inverse=(ur(quad)+ur(F(8192))*defect)**2
    cross=F(2*sum(y*r+abs(y)for y,(p,r)in zip(f,neg)),D*Y)
    direct=F(B0['raw'])+cross-F(sum(y*y for y in f),D**2)
    center,coeff,high=budget(cam,tag)if source is None else source
    rest=[F()]*13;actual=rest.copy()
    heads=[h for h,_,_,_ in read('density_hist_band/rows')if len(h)<=24]
    for (g,e),(p,v),y,h in zip(coeff,neg,f,heads,strict=True):
        w=ur(F(p,500))
        residual=abs(g+w*y/t)+e+F(abs(y),t*10**30)
        rest[len(h)//2]+=residual**2
        actual[len(h)//2]+=(abs(g)+e)**2
    cost=(direct+inverse)/(4*k*tau)
    assert cost>0
    low=sum(rest)
    remain=sum(high.values())
    tail=tau*(low+remain)/(4*d)
    value=center+cost+tail
    raw=center+F(B0['error'])*ur(remain+sum(actual))
    assert center<value<raw
    return dict(ridge=str(tau),low_energy=[out(h)for h in actual],residual_energy=[out(h)for h in rest],
        high={str(i):out(r)for i,r in high.items()},defect=out(defect),quad=out(quad),inverse=out(inverse),
        cross=out(cross),direct=out(direct),center=out(center),band=out(cost),tail=out(tail),
        direct_Cauchy=out(raw),actual_fourth=out(value),matrix_rms=out(ur(value)))
def verify(space):
    sys.path.insert(0,str(here.parent/'density_outer'))
    import signed as s
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    E,neg=matrix(space)
    trial=read('density_hist_band/trial')
    keys=list(itertools.product('AB',('plus','minus')))
    actions=s.exact_mv(space,[trial[a][b]['x']for a,b in keys])
    out={j:{}for j in 'AB'}
    for (c,t),a in zip(keys,actions,strict=True):
        q=row(trial[c][t],neg,E,a,c,t)
        print(c,t,q['band'],q['tail'],q['actual_fourth'],q['matrix_rms'],flush=True)
        out[c][t]=q
    return out
if __name__=='__main__':
    data=verify(Path(sys.argv[1]))
    f=here/'checked.json'
    if f.is_file():assert data==json.loads(f.read_bytes())
    elif '--save'in sys.argv:
        with f.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
