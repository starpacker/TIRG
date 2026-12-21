"""Same three gauge events, deterministic clipping and rejected-channel tail update."""
import json,sys,math
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from mpmath.libmp import to_rational
iv.dps=55
R=iv.mpf
here=Path(__file__).resolve().parent
source=here.parents[1]/'goal03r4_next'
def out(x,sgn=1,d=18):
    f=F(*to_rational(x._mpi_[int(sgn==1)]))
    n=sgn*math.ceil(sgn*f*10**d)
    assert n>=0
    return f'{n//10**d}.{n%10**d:0{d}d}'
def read(path):
    return json.loads(path.read_bytes())
def event(key,n,N,rate,total):
    rows=[json.loads(t) for t in (source/'gauge'/(key+'.jsonl')).read_bytes().splitlines()]
    assert [r['j'] for r in rows]==list(range(n))
    assert sum(r['total'] for r in rows)==total and len({r['sha256'] for r in rows})==n
    if rate<0:assert min(r['low'] for r in rows)>1.e-9
    return (1-iv.exp((R(total)/2**44-R('8.6'))/N))/rate
def operator(l,g,r,d,e,tail):
    q=(source/'dynamic_review/prefix.tsv').read_text('ascii').splitlines()[1:]
    x={int(row.split()[0]):R(row.split()[1])/10**12 for row in q}
    v=R(q[-1].split()[2])/10**18
    assert set(x)==set(range(48,65)) and 0<v<R('4.72e-12')
    z=R('.62632568')
    a,b=R('.008'),R('.00175')
    beta=b*(1-(1-a)**16)/a
    y=[x[i] for i in range(48,64)]
    tv=v*(1+iv.log(2/v))
    assert g+tail-r>0
    terms=dict(combined=l/z,net_gate=(g+tail-r)/z,reference=iv.exp(-R(15)),
        initial=R('2.2')*(1+beta)*(y[0]+d)**2,
        all_steps=sum((v+e)**2 for v in y)/60,gate=4*(sum(y)/16+e)**2/R('4.6'))
    k=sum(terms.values())/12+tv
    return k,dict(group12={k:out(t) for k,t in terms.items()},single_TV_cost=out(tv,1,22))
def kappa():
    caps=read(here/'cap.json')
    l=event('static_exact',512,2**23,R('.999')/233,-2142896393833607)
    g=event('fullgate',512,2**26,R('.999')/2070,-1430024432832865)
    r=event('aligned',128,2**17,R(-3),13498578240720521)
    cost0,_=operator(l,g,r,R('.000458092'),R('.001370161'),R('.00004'))
    assert out(cost0,d=14)==read(source/'fifth_bounds.json')['B_drive_information_upper']
    tail=R('.00002192')
    assert R((source/'gate_review/tail.txt').read_text('utf-8').split()[-1])<tail
    return operator(l,g,r,R(caps['clipped48']),R(caps['symmetric']['9']),tail)
def relaxation():
    s=R('.031')
    js=((1+s)*iv.log(1+s)+(1-s)*iv.log(1-s))/2
    kl=s*iv.log((1+s)/(1-s))
    assert 12*js<R('.00362582')/R('.62632568') and kl>4*js
    return dict(label_information=out(js,-1),product=out(12*js),KL_over_label=out(kl/js,-1))
def quote():
    K,terms=kappa()
    assert 3*iv.exp(R('-8.6'))<R('.000553')
    history=read(source/'fifth_bounds.json')
    fixed=history['joint']
    a,b=[fixed['channels'][i]['I'] for i in 'AB']
    assert history['B_drive_information_upper']=='0.00069348642205'
    lo=read(here/'lower.json')
    B1=R(b[1])+R('4.59')*(R(out(K))-R(history['B_drive_information_upper']))
    W=iv.log(R(a[1])/R(a[0]))+2*iv.log(R(out(B1))/R(lo['B_lower']))
    risk=fixed['failure_union_upper']
    assert risk==read(here.parent/'density_mh_focus/checked.json')['inherited_failure_union']
    return dict(B_drive_information_upper=out(K),B_lower=lo['B_lower'],B_upper=out(B1),
        B_mean_lower=lo['B_mean_lower'],B_second=lo['B_second'],W_upper=out(W),
        terms=terms,symmetry_relaxation=relaxation(),inherited_failure_union=risk,
        added_failure_allowance='0',confirmation_opened=False)
if __name__=='__main__':
    assert __debug__
    q=quote()
    print(json.dumps(q,indent=2))
    path=here/'checked.json'
    if sys.argv[1:]==['--write']:
        with path.open('x',encoding='ascii') as f:json.dump(q,f,indent=2);f.write('\n')
    else:assert q==read(path)
