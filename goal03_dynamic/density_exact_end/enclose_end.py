"""Signed all-support end of D.M. Rational rounding bill and two dual checks."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as Q
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_full_drift'))
from balance import evaluate
sys.path.insert(0,str(here.parent/'density_drift_audit'))
from dual import verify_dual,root,read,upper,lower
assert __debug__
base=read('density_full_drift/enclosed')
src=read('density_full_mark/gradient')
def up(x):return upper(x,10)
def component(f):
    t=read('density_exact_end/face'+str(f))
    m,n=src['orders'][7:]
    assert (t['m'],t['n'],t['f'])==(m,n,f)
    cap=math.comb(7,f)*(7-f)*m+(math.comb(8,f)*(8-f)*n if f>3 else 0)
    ns=2**min(8,max(0,(cap//5100000).bit_length()))
    assert len(t['entries'])==len(t['values'])==ns
    peak=groups=count=0
    y={}
    for rc,(raw,mag) in zip(t['entries'],t['values']):
        assert len(rc)==18 and all(type(x)==int and x>=0 for x in rc)
        g,p=rc[16:]
        assert 0<=g<=p<35000000 and (g or not p)
        peak=max(peak,p);groups=max(groups,g);count+=p
        assert len(raw)==len(mag)==4
        for j,(i,r,s)in enumerate([(10,3,3),(9,3,3),(9,3,2),(9,2,2)]):
            assert len(raw[j])==len(mag[j])==4
            for k,(v,w)in enumerate(zip(raw[j],mag[j])):
                ops=rc[4*j+k]
                assert ops<=g*3444**2 and abs(v)<=w and (ops or w==0)
                if k==f+r+s-i and k<=s:
                    key=(i,r,s,k)
                    y[key]=y.get(key,Q())+v
                else:assert not ops
    assert count<=cap
    return dict(peak=peak,groups=groups,count=count),y
def gram():
    stats={};vals={}
    for f in range(3,8):
        z,b=component(f)
        stats[str(f)]=z
        assert not b.keys()&vals.keys()
        vals.update(b)
    assert len(vals)==14
    D=12500000+2*max(a['peak']for a in stats.values())+max(a['groups']for a in stats.values())
    out={}
    for i in [9,10]:
        a=Q(base['dual']['inputs'][i-6])
        assert a>Q(base['high'][i-6])
        z=sum(x*(1+(r!=s)) for (j,r,s,k),x in vals.items() if j==i)
        err=Q(D,2**53-D)*a*a+Q('1e-90')
        assert z>err
        out[str(i)]=dict(square=str(z),abs_norm=str(a),square_error=upper(err),cap=up(root(z+err)))
    return dict(stats=stats,depth=D,terms={'_'.join(map(str,k)):str(v) for k,v in sorted(vals.items())},high=out)
def eight():
    e=read('density_exact_end/eight')
    assert e['source']==src['sha256'] and e['basis']=='bd72f173f8e508cd6a7fb9f0560c0c3eb2a162176ec82fc45e7a6c2b1ee383d3'
    assert len(e['visits'])==6 and 0<e['visits'][4]<=31142228
    counts=e['visits'][:4]
    D=sum(counts)+100000
    guard=Q(1,10**6)
    assert all(i>0 for i in counts) and Q(D,2**52-D)<guard and D>32000000
    assert len(e['bins'])==2
    neg=Q()
    for j,(x,y)in enumerate(zip(*e['bins'],strict=True)):
        assert x>=0 and y>=0 and (not j%2 or not x+y)
        assert abs(x-y*(8*Q('2.974')+9*j))<=x*guard
        neg+=y
    assert j==72
    er=guard*Q(base['envelope'][8])/root(Q('23.79'))
    return dict(depth=D,square=str(neg),drift_error=upper(er),cap=up(root(neg/(1-guard))+er))
def run(params):
    z=gram();z['high']['8']=eight()
    caps=base['high'][:2]+[z['high'][str(i)]['cap'] for i in range(8,11)]
    d=evaluate(caps,params)
    price,b=verify_dual(caps,d['params'])
    assert abs(Q(d['total'])-price)<Q('1e-17')
    fee=max(price,Q(d['total']))+Q(base['low_fee'])
    a,c=map(Q,base['center'])
    return dict(**z,dual=d,second=b,low_fee=base['low_fee'],center=base['center'],
        total=upper(fee),interval=[lower(a-fee),upper(c+fee)],marked=None,physical_sign=None,
        reopen=False,gate_D=False)
if __name__=='__main__':
    params=None if '--fit'in sys.argv else read('density_exact_end/bounded')['dual']['params']
    print(json.dumps(run(params),indent=1))
