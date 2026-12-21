"""Recalculate the late force and grouped terminal factors on the updated common coupling."""
from install import here,json,sys,set_angles,set_static,angular_module,load,F
from importlib.util import spec_from_file_location,module_from_spec
def module(name):
    spec=spec_from_file_location('tilted_'+name.replace('/','_'),here.parent/(name+'.py'))
    x=module_from_spec(spec)
    spec.loader.exec_module(x)
    return x
def direct():
    x=module('late_fields/check')
    set_angles()
    saved=x.mm.angle
    set_static(x.mm)
    x.mm.angle=saved
    return x.run()
def group(f,search):
    n='joint_forces' if f else 'joint_modes'
    sys.path.insert(0,str(here.parent/n))
    if f:
        import force_propose as y
        d=y.D
        name='force_anchors'
    else:
        import directions as d
        y=module('joint_modes/propose')
        name='anchors'
    angular_module(d)
    if search:
        keys=load(n+'/'+name)
        return {k:y.solve(k) if f else y.solve(int(k[0]),int(k[1:])) for k in keys}
    data=load('tilted/'+name)
    return {k:y.check(k,v) if f else d.check(int(k[0]),int(k[1:]),v) for k,v in data.items()}
def single():
    sys.path.insert(0,str(here.parent/'strong_score'))
    import force as f
    a=set_angles()
    w=f.w
    for mod in (f.measure,f.one,f.x,f.measure.fs,w):
        assert mod.displacement is w.displacement
        mod.displacement=a.displacement
    w.one=f.measure.fs.better
    return {k:f.x.manual(k,'D') for k in (9,18,45)}
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='single':data=single()
    elif mode=='direct':data=direct()
    elif mode=='source':
        a=set_angles()
        sys.path.insert(0,str(here.parent/'strong_score'))
        import source as x
        assert not x.cp.price.cache_info().currsize and not x.mm.item.cache_info().currsize
        x.cp.angle=a.curl_angle
        set_static(x.mm)
        data=x.run(x.load('strong_score/plan'))
    else:
        assert mode in ('force','terminal')
        data=group(mode=='force','--propose' in sys.argv)
    print(json.dumps(data,indent=1))
