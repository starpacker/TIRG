"""Original five-frame law. Execute each stage in an isolated interpreter."""
from repaired import root,F,rr,end,R,addpath,compose,call
from mpmath import iv
from pathlib import Path
import json,sys,subprocess
def decode(args):
    import window
    assert len(args)==6
    return window.Forms({t:(F(args[i]),F(args[i+1])) for i,t in zip(range(0,6,2),window.ticks)})
def part(key,args):
    sys.path.insert(0,str(root.parent))
    addpath('timeblock')
    if key=='energy':
        assert not args
        import window
        return window.collect()
    if key=='atom':
        assert not args
        import reduced
        return reduced.atom()
    if key=='correlation':
        assert not args
        addpath('weakdual/ising')
        import sign_price
        return dict(delta=sign_price.check(),shrink=sign_price.shrink)
    forms=decode(args[:6])
    rest=list(map(F,args[6:]))
    e,o=forms.pole(F(0))
    if key=='back':
        import spectral
        v=dict(zip(('mean','even2','odd2','signed'),rest))
        return spectral.endpoint(forms,v,spectral.verify())
    if key=='bridge':
        import bridge
        base=end(bridge.baseline.primary(),0)
        stop=end(bridge.price(forms,base),0)
        assert base>=F('.002493723') and stop>0
        return dict(stop=stop,trial=base)
    if key=='power':
        import cluster
        return cluster.part('power',[e,o])
    if key=='folded':
        D,N=rest
        addpath('bundle')
        import lines_a
        return lines_a.quote(D,N,*forms.pole(F(1)))
    if key in ('readout','capacity','triple'):
        stop,=rest
        if key in ('capacity','readout'):
            addpath('orthogonal/'+key)
            import price as endpoint
            assert Path(endpoint.__file__).resolve()==root/'orthogonal'/key/'price.py'
        else:
            addpath('orthogonal/stop')
            import endpoint
            assert Path(endpoint.__file__).resolve()==root/'orthogonal/stop/endpoint.py'
        mu,m,kl=endpoint.price(e,o,stop)
        return dict(mean=end(mu,0)/250,second=end(m),kl=end(kl,0))
    if key in ('moment','soft','even'):
        # Only the first 48 impulses enter this expression. Use the exact
        # transfer RMS for 48, via the same interface normalised by 64.
        if key=='moment':
            addpath('gate_moment')
            import quote_moment as quote_m
            assert quote_m.dynamic=='.000310599'
        elif key=='soft':
            addpath('gate_soft')
            import quote_soft as quote_m
            assert quote_m.dynamic=='.000379218'
        else:
            addpath('gate_lift/martingale')
            import quote_m
        fees=(F('495e-9'),F('955e-9'))
        upper=[end(iv.sqrt(rr(forms.base[q][F(0)]))+iv.sqrt(R(48))/8*rr(f))-f
                  for q,f in enumerate(fees)]
        assert min(upper)>0 and upper[0]<=e and upper[1]<=o
        a,j,d=quote_m.quote(*(x*10**9 for x in upper))
        return dict(upper_a=end(a),js=end(j),even=end(d))
    if key in ('orbit','channel'):
        atom,=rest
        import combine_profile
        return combine_profile.price(forms,atom,conjugate=key=='orbit')
    raise KeyError(key)
def run(key,*args):
    cmd=[sys.executable,'-B','-X','utf8','-u',str(Path(__file__).resolve()),key,*map(str,args)]
    s=subprocess.check_output(cmd).decode().replace('\r','').strip().splitlines()
    assert s[-1].startswith('receipt ')
    print('\n'.join(s[:-1]),flush=True)
    d={k:F(x) for k,x in json.loads(s[-1][8:]).items()}
    print('component',key,{k:float(v) for k,v in d.items()},flush=True)
    return d
def calc(control=False):
    addpath('timeblock')
    import window
    if control:
        import population
        source=population.convert(json.loads((root/'reduced.txt').read_text().splitlines()[-1]))
        v=source['t4']
        energy={k+str(t):v[k] for t in (0,1,8) for k in ('even','odd')}
        back=source['back']
        labels=source['labels']
    else:
        energy=run('energy')
    forms=window.primary(energy)
    cols=[z for t in window.ticks for z in forms.raw[t]]
    ef,of=forms.pole(F(1))
    ep,op=forms.pole(F(0))
    assert 0<ep<=ef and 0<op<=of
    d=dict(forms=energy,t4=dict(even=ef,odd=of),prep=dict(even=ep,odd=op))
    if not control:
        back=call('back',ef,of)
        labels=call('labels')
    d['labels']=labels
    d['back']=run('back',*cols,*(back[k] for k in ('mean','even2','odd2','signed')))
    d['bridge']=run('bridge',*cols)
    d['triple']=run('triple' if control else 'capacity',*cols,d['bridge']['stop'])
    d['power']=run('power',*cols)
    d['upper']=run('even' if control else 'soft',*cols)
    atom=run('atom')['credit']
    d['orbit']=run('channel' if control else 'orbit',*cols,atom)
    d['tails']=call('relief',ep,op,d['upper']['js']+d['orbit']['kappa'])
    if not control:
        d['basic_tails']=call('relief',ep,op,d['upper']['js']+d['orbit']['basic_kappa'])
        d['folded']=run('folded',*cols,d['upper']['even'],d['tails']['n48'])
        d['upper']['old_fee_price']=d['upper']['upper_a']
        d['upper']['upper_a']=min(d['folded']['upper'],d['upper']['old_fee_price'])
    return compose(d)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1:] in ([],['--control']):
        print(json.dumps(calc(len(sys.argv)>1),default=str))
    else:print('receipt '+json.dumps(part(sys.argv[1],sys.argv[2:]),default=str))
