"""Physical history charges. Only take minima after projection to a mu expectation."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'six_defect'))
import static_mom as sm
import history as h
import reverse as rv
from weighted import rt
from math import comb,prod
def load(path):return json.loads((here.parent/(path+'.json')).read_bytes())
def out(x):
    n=-((-x*10**20)//1)
    return str(n//10**20)+'.'+str(n%10**20).zfill(20)

def calculate(mix):
    # No earlier calculation has populated any of the cache entries.
    def joint(r,e):return sm.interpolate(mix[e],r)
    assert not sm.price.cache_info().currsize and not rv.normp.cache_info().currsize
    assert not h.directed.cache_info().currsize
    sm.joint=h.joint=rv.joint=joint
    result=load('tail/account')
    costs=load('weighted_cv/checked')
    w=load('six/kernel')
    J=load('six_j/checked')
    E=load('six_defect/lyap_price')
    U={int(k):F(v) for k,v in result['used_U'].items()}
    radial=[sm.moment(j) for j in range(8)]
    for j,x in enumerate(radial):
        U[j]=min(x,U[j])
    # Single-time prices of physical U^j |X_i|^6, with independent complete proofs.
    old=load('six_defect/history')
    bounded={k:[h.leg6(j,k) for j in range(5)] for k in h.indices}
    legs={k:[min(v,F(t)) for v,t in zip(bounded[k],old['X_leg'][str(k)])] for k in h.indices}
    measures={}
    slots=dict(a=9,d=18,c=45)
    total=F(result['stationary_abs_upper'])
    subset=F()
    for label,k in slots.items():
        t=str(k)
        previous=result['reverse_bounds'][t]
        j0=F(E['mode'][t][0]['upper'])
        est=[j0]+[F(costs[t]['weighted'][str(j)]['upper']) for j in range(1,4)]
        def norm(kind,j):
            if not j:return rv.normp(k,kind,F(2))
            return min(rv.normp(k,kind,F(2*m,m-j))*sm.up(U[m],F(j,2*m))
                       for m in range(2*j,13))
        def forward(j):
            return min(norm('R',j),F(previous['R_rms_weighted'][j]))
        def vortex(j):
            return min(norm('U',j),F(previous['Uf_rms_weighted'][j]))
        # D^- = R - 2(v - U_flow); T may also be bounded by its previously paid projection.
        rem=[min(rt(F(previous['T2_weighted'][j])),rt(est[j])+vortex(j)) for j in range(4)]
        price=[min((forward(j)+2*rem[j])**2,F(previous['Dm2_weighted'][j])) for j in range(4)]
        other=[9,45,18,18]
        other.remove(k)
        def late(l):return prod(sm.up(h.semigroup(6-l,legs[o]),F(1,6)) for o in other)
        def full(l):return rt(h.semigroup(l,price))*late(l)
        def aligned(l):return rt(h.semigroup(l,price)*F(J[label+str(12-2*l)]['upper']))
        uniform=min(full(2),full(3))
        same=min(aligned(2),aligned(3),uniform)
        fees=[F(),F()]
        counts=[0,0]
        for term in w['details']:
            if term['slot']!=label:continue
            b=int(all(time==-1 for slot,time in term['rem']))
            fees[b]+=F(term['variation'][1])
            counts[b]+=1
        cost=fees[0]*uniform+fees[1]*same
        total+=cost
        subset+=same*fees[1]
        measures[label]=dict(groups=counts,charges=list(map(out,fees)),Dminus2=list(map(out,price)),
                 uniform=out(uniform),aligned=out(same),integrated=out(cost))
    assert total<F(result['full_six_centered_abs_upper'])
    return dict(reopen=False,gate_D=False,leg6_analytic={i:list(map(out,v)) for i,v in bounded.items()},
        U_analytic=list(map(out,radial)),charges=measures,stationary=result['stationary_abs_upper'],
        aligned_price=out(subset),sector_upper=out(total),
        conditional_risk_unchanged='0.01540271827514',unpriced='All other sectors and signed finite F')

def inputs(path='stein/transfer'):
    r=load(path)
    def col(e):return {int(k):F(v[str(e)]['upper']) for k,v in r.items()}
    return {F(0):{p:x**p for p,x in col('root').items()},F('.1'):col('1/10'),F(1):col('1')}

if __name__=='__main__':
    assert __debug__
    print(json.dumps(calculate(inputs()),indent=2))
