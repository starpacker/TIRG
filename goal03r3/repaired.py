"""Post-withdrawal marginal calculation. Check upstream events separately before use."""
from marginal import root, F, R, rr, end, D, addpath
from pathlib import Path
import subprocess,sys,json
def label_prices():
    addpath('gibbs_fix')
    import honest
    assert honest.angular()
    addpath('label')
    import pay,short
    pay.iv.dps=70
    pay.EX.update(short.short())
    points=json.loads((root/'label/report.json').read_text())['grid']
    assert all(x['i']<y['i'] for x,y in zip(points,points[1:]))
    for x in points:
        _,cost,_,_=pay.option(x['i'],x['j'],x['k'])
        assert cost < rr(F(x['H'])),x
    print('reproved',len(points),'label prices from the new angular event and 338')
    return dict(count=F(len(points)))

def part(key,args):
    if key=='orbit':
        addpath('source_fix')
        import rebase
        rebase.install()
        import marginal
        result=marginal.component(key,args)
        rebase.guard()
        return result
    if key in ('t4','back'):
        import marginal
        data=marginal.component(key,args)
        assert not any(tag in sys.modules for tag in ('law','calendar_bound','project'))
        return data
    if key=='labels':return label_prices()
    e,o,*rest=map(F,args)
    assert e>0 and o>0
    if key=='power':
        addpath('source_fix')
        import bound_a
        value=end(bound_a.price(e,o))
        assert value<F('.006742437')
        return dict(second=value)
    if key=='bridge':
        addpath('source_fix')
        import bridge_new
        base=end(bridge_new.primary(),0)
        stop=end(bridge_new.price(e,o,base=base),0)
        assert base>=F('.002493723') and stop>0
        return dict(stop=stop,trial=base)
    if key=='triple':
        stop,=rest
        addpath('lower_fix')
        import price
        mu,m,kl=price.price(e,o,stop,mode='fresh')
        return dict(mean=end(mu,0)/250,second=end(m),kl=end(kl,0))
    if key=='even':
        addpath('gate_lift')
        import restored
        a,j,d=restored.quote(e*10**9,o*10**9)
        return dict(upper_a=end(a),js=end(j),even=end(d))
    if key=='relief':
        J,=rest
        addpath('source_fix')
        import rebase
        cal=rebase.install()
        addpath('relief')
        import paired
        assert paired.grid is cal.grid
        z=paired.from_rms(e,o,J)
        rebase.guard()
        return z
    raise KeyError(key)

def call(key,*args):
    cmd=[sys.executable,'-B','-X','utf8','-u',str(Path(__file__).resolve()),key,*map(str,args)]
    s=subprocess.check_output(cmd).decode().replace('\r','').strip().splitlines()
    assert s[-1].startswith('receipt ')
    print('\n'.join(s[:-1]),flush=True)
    d={k:F(x) for k,x in json.loads(s[-1][8:]).items()}
    print('component',key,{k:float(v) for k,v in d.items()},flush=True)
    return d

def compose(data):
    t4,bridge,triple,power,back,orbit,even,tails=(data[k] for k in ('t4','bridge','triple','power','back','orbit','upper','tails'))
    a2,b2=power['second'],triple['second']
    a0,b0=back['mean'],triple['mean']
    assert min(a0,b0,a2,b2)>0
    assert a0*F('2.36')<a2 and b0*F('.48')<b2
    al=2*a0*a0/a2
    bl=2*b0*b0/b2
    assert bl>=triple['kl']
    ah=even['upper_a']
    bh=tails['upper_b']
    assert al<ah and bl<bh
    def Qcap(J):
        x,y=F(0),F(1)
        for k in range(60):
            mid=(x+y)/2
            if mid/2+mid**2/12+mid**3/30>J:y=mid
            else:x=mid
        return y
    qa=Qcap(even['js'])
    qb=Qcap(even['js']+orbit['kappa'])
    assert qa>al/2 and qb>bl/2
    def dec(x):return D(x.numerator)/D(x.denominator)
    l=dec(al).ln()-2*dec(bh).ln()
    h=dec(ah).ln()-2*dec(bl).ln()
    print('Conditional on the corrected primitive events and arithmetic checks.')
    print('A and B',*map(float,(al,ah,bl,bh)))
    print('R',l,h,h-l)
    return dict(**data,kl=dict(al=al,ah=ah,bl=bl,bh=bh),
                residual=dict(qa=qa,qb=qb,a=qa-al/2,b=qb-bl/2))

def calc():
    d={'t4':call('t4')}
    eo=d['t4']['even'],d['t4']['odd']
    d['bridge']=call('bridge',*eo)
    d['triple']=call('triple',*eo,d['bridge']['stop'])
    for p in ('power','back','orbit'):d[p]=call(p,*eo)
    d['upper']=call('even',*eo)
    d['labels']=call('labels')
    d['tails']=call('relief',*eo,d['upper']['js']+d['orbit']['kappa'])
    return compose(d)
if __name__=='__main__':
    if len(sys.argv)>1:
        v=part(sys.argv[1],sys.argv[2:])
        print('receipt '+json.dumps({k:str(x) for k,x in v.items()}))
    else:print(json.dumps(calc(),default=str))
