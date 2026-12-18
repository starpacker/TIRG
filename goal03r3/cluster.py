"""First common-law check of the window second moments and sequential sign bound."""
from repaired import root,F,rr,end,R,addpath,compose,call
from pathlib import Path
import json,sys,subprocess
def part(key,args):
    e,o,*rest=map(F,args)
    assert e>0 and o>0
    sys.path.insert(0,str(root.parent))
    if key=='power':
        addpath('orthogonal')
        import window_action
        return dict(second=end(window_action.price(e,o)))
    if key=='triple':
        stop,=rest
        addpath('orthogonal')
        import hs_price
        mu,m,kl=hs_price.price(e,o,stop)
        return dict(mean=end(mu,0)/250,second=end(m),kl=end(kl,0))
    if key=='even':
        addpath('gate_lift/martingale')
        import quote_m
        a,j,d=quote_m.quote(e*10**9,o*10**9)
        return dict(upper_a=end(a),js=end(j),even=end(d))
    raise KeyError(key)
def run(key,*args):
    cmd=[sys.executable,'-B','-X','utf8','-u',str(Path(__file__).resolve()),key,*map(str,args)]
    s=subprocess.check_output(cmd).decode().replace('\r','').strip().splitlines()
    assert s[-1].startswith('receipt ')
    print('\n'.join(s[:-1]),flush=True)
    d={k:F(x) for k,x in json.loads(s[-1][8:]).items()}
    print('component',key,{k:float(v) for k,v in d.items()},flush=True)
    return d
def calc():
    import population
    data=population.convert(json.loads((root/'reduced.txt').read_text().splitlines()[-1]))
    d={k:data[k] for k in ('t4','back','orbit','bridge','labels')}
    eo=d['t4']['even'],d['t4']['odd']
    d['triple']=run('triple',*eo,d['bridge']['stop'])
    d['power']=run('power',*eo)
    d['upper']=run('even',*eo)
    d['tails']=call('relief',*eo,d['upper']['js']+d['orbit']['kappa'])
    return compose(d)
if __name__=='__main__':
    assert __debug__
    if len(sys.argv)==1:print(json.dumps(calc(),default=str))
    else:print('receipt '+json.dumps(part(sys.argv[1],sys.argv[2:]),default=str))
