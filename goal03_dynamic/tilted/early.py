"""Apply the same moment constraints to the early forward-drift interval."""
from install import here,set_angles,set_static,load,json,sys,F
from fields import module
def run():
    mode=sys.argv[1]
    a=set_angles()
    sys.path.insert(0,str(here.parent/'strong_score'))
    if mode=='mark':
        import mark
        for k,row in a.inputs.items():
            i=int(k)
            mark.d.radius[i]=min(mark.d.radius[i],F(row['s'])**i)
            mark.d.energy[i]=min(mark.d.energy[i],F(row['steps']['1']['gradient']))
        if '--propose' not in sys.argv:
            old=mark.d.read
            mark.d.read=lambda path:load('tilted/mark') if path=='strong_score/mark.json' else old(path)
        return mark.run()
    if mode=='gauss':
        sys.path.insert(0,str(here.parent/'early_gauss'))
        check=module('early_gauss/check')
        for k,row in a.inputs.items():
            tab=check.mov[k]
            tab['W0_root']=str(min(F(tab['W0_root']),F(row['s'])))
        result={}
        for i,t in enumerate('adc'):
            old=load('early_gauss/checked')[t]
            g=[list(map(F,row)) for row in old['gram']]
            result[t]=dict(force_center=old['force_center'],
                displacement=[dict(m=m,upper=check.out(v),r=r,k=k) for m in range(9)
                              for v,r,k in [check.estimate(m,g)]])
        return result
    assert mode=='early'
    e=module('strong_score/early')
    set_static(e.b.mm)
    f=sys.modules['force']
    for mod in (f.measure,f.one,f.x,f.measure.fs,f.w):
        assert mod.displacement is f.w.displacement
        mod.displacement=a.displacement
    raw=e.w.load
    updates={'early_gauss/checked':load('tilted/gauss'),'strong_score/mark':load('tilted/mark'),
             'burn_stein/transfer':a.inputs}
    for k,rec in raw('early_gauss/checked').items():
        updates['early_gauss/checked'][k]['rows']=rec['rows']
    e.w.load=lambda k:updates[k] if k in updates else raw(k)
    return e.run()
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
