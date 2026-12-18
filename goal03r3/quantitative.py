"""Rebuild original-protocol prices from time-sector and local-operator inequalities."""
from combined import root,F,rr,R,end,iv,call,run,addpath,compose
from pathlib import Path
import sys,subprocess,json
from correlated import correction
def part(key,args):
    sys.path.insert(0,str(root.parent))
    if key=='pool':
        assert not args
        addpath('perimeter')
        import pool
        return pool.collect()
    e,o,*rest=map(F,args)
    if key=='prefix':
        addpath('weakdual/prefix_credit')
        import retention
        assert Path(retention.__file__).resolve()==root/'weakdual/prefix_credit/retention.py'
        return dict(credit=retention.price(e,o))
    if key=='passive':
        addpath('orthogonal/powerloss')
        import price_a
        return dict(second=end(price_a.price(e,o)))
    if key=='three':
        stop,=rest
        addpath('orthogonal/powerloss')
        import price_b
        mu,s,k=price_b.price(e,o,stop)
        return dict(mean=end(mu,0)/250,second=end(s),kl=end(k,0))
    if key=='gate':
        addpath('gate_pair')
        import quote_pair
        assert Path(quote_pair.__file__).resolve()==root/'gate_pair/quote_pair.py'
        # Input is an upper-rounded square root of the uncharged pre energy / 64.
        u=[end(rr(x)+iv.sqrt(R(48))/8*rr(f))-f for x,f in zip((e,o),(F('495e-9'),F('955e-9')))]
        # The gate quote adds back f, not sqrt(48/64) f.
        a,j,d=quote_pair.quote(*(p*10**9 for p in u))
        return dict(upper_a=end(a),js=end(j),even=end(d),dynamic=F(quote_pair.dynamic))
    raise ValueError(key)
def independent(key,*args):
    line=[sys.executable,'-X','utf8','-B','-u',str(Path(__file__).resolve()),key,*map(str,args)]
    s=subprocess.check_output(line).decode().strip().splitlines()
    assert s[-1].startswith('receipt ')
    print('\n'.join(s[:-1]),flush=True)
    d={k:F(x) for k,x in json.loads(s[-1][8:]).items()}
    print('component',key,{k:float(v) for k,v in d.items()},flush=True)
    return d
def prepare(energy=None):
    addpath('timeblock')
    import window
    if energy is None:energy=independent('pool')
    forms=window.primary(energy)
    cols=[z for t in window.ticks for z in forms.raw[t]]
    ef,of=forms.pole(F(1))
    ep,op=forms.pole(F(0))
    assert 0<ep<=ef and 0<op<=of
    d=dict(forms=energy,t4=dict(even=ef,odd=of),prep=dict(even=ep,odd=op))
    back=call('back',ef,of)
    d['labels']=call('labels')
    d['back']=run('back',*cols,*(back[k] for k in ('mean','even2','odd2','signed')))
    d['bridge']=run('bridge',*cols)
    d['power']=independent('passive',ep,op)
    d['triple']=independent('three',ep,op,d['bridge']['stop'])
    atom=run('atom')['credit']
    o=run('orbit',*cols,atom)
    prefix=independent('prefix',ef,of)['credit']
    assert prefix<0
    o['prefix']=prefix
    for k in ('joint','basic_joint'):o[k]+=prefix
    correction(o,run('correlation'))
    d['orbit']=o
    return d
def calculate(d):
    ep,op=(d['prep'][s] for s in ('even','odd'))
    cols=[d['forms'][k+str(t)] for t in (0,1,8) for k in ('even','odd')]
    d['upper']=independent('gate',ep,op)
    for prefix in ('','basic_'):
        J=d['upper']['js']+d['orbit'][prefix+'kappa']
        d[prefix+'tails']=call('relief',ep,op,J)
    d['folded']=run('folded',*cols,d['upper']['even'],d['tails']['n48'])
    d['upper']['old_fee_price']=d['upper']['upper_a']
    d['upper']['upper_a']=min(d['folded']['upper'],d['upper']['old_fee_price'])
    return compose(d)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1:] in ([],['--prepare']):
        d=prepare()
        if not sys.argv[1:]:d=calculate(d)
        print(json.dumps(d,default=str))
    elif sys.argv[1:]==['--resume']:
        from population import convert
        d=convert(json.loads((root/'prepared.txt').read_text('utf-8').splitlines()[-1]))
        print(json.dumps(calculate(d),default=str))
    else:
        print('receipt '+json.dumps(part(sys.argv[1],sys.argv[2:]),default=str))
