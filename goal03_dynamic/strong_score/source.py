"""Weighted stationary current test in the full dissipative gradient metric."""
import sys,json
from pathlib import Path
from functools import cache
from fractions import Fraction as F
here=Path(__file__).resolve().parent
d=here.parent
sys.path.insert(0,str(d/'score_direct'))
import verify as sd
from common import mm,old,load,out,delta,budget
sys.path.insert(0,str(d/'score_pde'))
import prices as cp
from goal03_dynamic.tail_cv.verify import P,y,v,z,U,upper,convert,certify,split
m=F('.66871')
assert F(load('burn_stein/diagonal')['margin'])==m
# P[r][j] upper-bounds E s^(r-2-2j) w^(2j) T.
for r,t in load('burn_stein/transfer').items():
    r=int(r)
    if r not in mm.norms:continue
    mm.norms[r]=min(mm.norms[r],F(t['s'])**r)
    for i,price in enumerate(mm.P[r]):
        mm.P[r][i]=min(price,F(t['steps'][str(i+1)]['gradient']))
assert cp.P is mm.P and cp.norms is mm.norms
assert not mm.angle.cache_info().currsize and not cp.angle.cache_info().currsize
freq=[(K,F(K*K,625)/cp.d[i]) for i,K in cp.grid.items() if K]
a=max(x for K,x in freq)
a1=max(x/(1+m*K) for K,x in freq)
a2=F(1,2)/(1+9*m)
assert a==F('.15')
@cache
def curl(j,d,s):return F(out(cp.cost(j,d,s)))
@cache
def atom(j,b,s,k):return (y-s)**2+b*v,upper(j,b,s,k,False)/2
@cache
def test(j,b,s,e0,en):
    assert 0<j<=5 and b>0 and e0>0 and en>0
    # Nonzero output via H-weighted Cauchy, zero output independent of y.
    B=(a1+b*a2)/en+b*a/e0
    return F(out(curl(j,b,s)/4+j*j*B*curl(j-1,b,s)))
@cache
def item(K,key):
    l,*args=key
    if l=='all':
        return F(load('joint/table')['V'][1]),[P(1)]*4
    if l=='mode':
        return mm.h.sized[K]*F(load('six_defect/weighted')['mode'][str(K)][0]['upper']),[P(0),P(0),P(1),P(1)]
    j,b,s,e0,en=args
    b,s,e0,en=map(F,(b,s,e0,en))
    assert l=='power' and en<=1
    reward=min(1-e0,(1+9*m)*(1-en))
    vec=[]
    for C in (reward,(1+m*K)*(1-en)):
        for k in (9,81):
            H,L=atom(j,b,s,k)
            vec.append(C*H**j-L)
    return test(j,b,s,e0,en),vec
def verify(K,p,plan):
    c=F()
    vals=[P(0),P(0),-U**p,-U**p]
    for *key,val in plan:
        x=F(val)
        assert x>=0
        fee,z=item(K,tuple(key))
        c+=x*fee
        vals=[a+x*b for a,b in zip(vals,z,strict=True)]
    stats=[certify(convert(f,s,t)) for f in vals for s in (-1,1) for t in (0,1)]
    return dict(velocity2=out(c/mm.h.sized[K]),boxes=sum(q for q,_ in stats),depth=max(q for _,q in stats))
def direct(K,p):
    key=f'{K}_{p}'
    n=str(p)
    g=F(sd.score[str(K)][n]['velocity2'])
    force=F(load('force_review/rms')[str(K)]['D'][p])
    costs={'triangle':(force+2*cp.rt(g))**2}
    if p>=2:
        a=sum(sd.comb(p,l)*budget(K,p-l,l) for l in range(p+1))
        b=sum(sd.comb(p-2,l)*budget(K,p-2-l,l) for l in range(p-1))
        costs['cross']=4*g+2*old.radial(p)+F(4,3)*((K+F('2.974'))**2*a+(2*p*delta)**2*b)
    if key in load('score_direct/refined'):
        costs['dual']=F(sd.build(K,p,load('score_direct/refined')[key])['Dminus2'])
    return costs
def run(plans):
    before=load('score_direct/verified')['Dminus2']
    data={}
    values={}
    for K,s in zip(mm.K,'adc'):
        values[s]=[before[s][0]]
        for p in range(1,5):
            key=f'{K}_{p}'
            r=verify(K,p,plans[key])
            prev=sd.score[str(K)][str(p)]
            r['old_vel']=prev['velocity2']
            prev['velocity2']=min((r['old_vel'],r['velocity2']),key=F)
            opts=direct(K,p)
            opts['previous']=F(before[s][p])
            r['costs']={k:out(x) for k,x in opts.items()}
            values[s].append(out(min(opts.values())))
            data[key]=r
    return dict(output_zero=str(a),input_zero_damped=str(a1),remaining=str(a2),
                values=data,Dminus2=values)
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(load('strong_score/plan')),indent=1))
