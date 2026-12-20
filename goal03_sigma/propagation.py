"""First and only M1 checkpoint. Rational Dyson bound and exact harmonic extraction."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, permutations, combinations
from math import comb, factorial, isqrt, prod
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import TIRG_03_Sigma_check as fixed
m=Q('2.974')
beta=Q('.824')
h=Q('.004')
g=Q('.02')
zero=(0,0,0)
a,b,c=(1,0,0),(1,1,0),(1,2,0)
neg=lambda z:tuple(-x for x in z)
legs=(a,c,neg(b),neg(b))
dot=lambda x,y:sum(i*j for i,j in zip(x,y))
total=lambda v:tuple(map(sum,zip(*v)))
modes={i for i in product(range(-3,4),repeat=3) if dot(i,i)<=9}
assert len(modes)==123 and __debug__


def end(x, high=False, n=25):
    k=10**n
    p=-((-x*k)//1) if high else x*k//1
    s='-' if p<0 else ''
    return s+str(abs(p)//k)+'.'+str(abs(p)%k).zfill(n)


def bounds(x,y):
    return [end(x),end(y,True)]


def weights():
    # Preserve actual frame order, identify global time translates and duplicate -b.
    out=defaultdict(Q)
    for t,w in fixed.weights().items():
        u=tuple(x-min(t) for x in t)
        out[u[:2]+tuple(sorted(u[2:]))]+=w
    assert all(sum(abs(x) for x in total(s))>0 for k in range(1,4)
               for s in combinations(legs,k))
    assert sum(map(abs,out.values()))==Q(475,12)
    for t,w in out.items():
        u=tuple(max(t)-x for x in t)
        assert out[u[:2]+tuple(sorted(u[2:]))]==-w
    return {t:w for t,w in out.items() if w}


def generator():
    # Actual grad-squared ordered pairs. Each ordered triple has weight -1/6.
    pairs=defaultdict(int)
    quad=defaultdict(Q)
    for x,y in product(modes,repeat=2):
        k=total([x,y])
        pairs[k]+=1
        if k in modes:
            quad[k]+=abs(-9*g*dot(x,y)-beta/2)
    def costs(k):
        return (abs(-beta-beta**3/6) if k==zero else Q(0),
                abs(m-1-beta**2/2),quad[k],
                Q(sum(pairs[total([k,neg(t)])] for t in modes),6))
    return {i:costs(i) for i in modes}


def upper(w):
    # Weighted coefficient sum on all polynomials after the signed sum.
    # The majorant works without cancellations too. It is not a lower price.
    M6=prod(Q(123+2*(j-2))/Q('.16') for j in (2,4,6))
    u=Q(7)
    assert M6<(u-beta)**12
    rows=generator()
    force=max(sum(v*u**(r-1) for r,v in enumerate(row)) for row in rows.values())
    def ou(k):
        return sum(Q(factorial(k),factorial(k-2*j)*2**j*factorial(j))/(m*u*u)**j
                   for j in range(k//2+1))
    # At most five OU gaps. Only intervals before a D (in backward traversal)
    # need decay on the infinite time domain. Constant terms there are killed.
    cap=u**4*ou(8)**5*4*6*8*force**3
    charges=defaultdict(Q)
    for t,wt in w.items():
        T=h*max(t)
        # k of the three insertions after first exposure, 3-k before it.
        pre=sum(T**k/factorial(k)/m**(3-k) for k in (0,1,2))
        far=max(Q(0),T-2*h)**3/6
        charges['before_first']+=abs(wt)*pre
        charges['near']+=abs(wt)*(T**3/6-far)
        charges['far']+=abs(wt)*far
    for k in charges:
        charges[k]*=cap/h**2
    assert sum(charges.values())>0
    # Also valid independently of old angular and sampling inputs.
    return dict(radial_sixth_upper=end(M6,True),weighted_derivative_per_slot=end(force,True),
                ou_gap_bound=end(ou(8),True),physical_remainder_abs_upper={
                    k:end(v,True,3) for k,v in charges.items()},
                full_remainder_abs_upper=end(sum(charges.values()),True,3))


def split(chain,root):
    # Reconstruct the highest homogeneous component by reverse coalescence.
    # A retained monomial must have the desired multiset of descendants.
    res=defaultdict(Q)
    for subset in combinations(range(len(chain)),3):
        k=total([chain[i] for i in subset])
        if k not in modes:continue
        earlier=tuple(sorted([k]+[z for j,z in enumerate(chain) if j not in subset]))
        res[earlier]=Q(0)
    assert len(res)==1
    before=next(iter(res))
    for i,x in enumerate(before):
        leftover=list(chain)
        for j,z in enumerate(before):
            if j!=i:leftover.remove(z)
        assert total(leftover)==x
        res[before]-=Q(len(set(permutations(leftover))),6)
    if len(before)==1:
        assert before==(root,)
    return before,res[before]


def phase_price(w):
    # Only one harmonic of the difference is needed. Equal times are grouped
    # before testing which terms survive, including genuine three-time words.
    target=[1,2,2,5]
    assert sorted(dot(x,x) for x in legs)==target
    early=[t for t in w if sum(i==0 for i in t)==3 and t[0]>2]
    assert early==[(3,0,0,0)]
    weight=w[early[0]]
    chain=tuple(sorted([a]+[zero]*6))
    mult=weight
    rates=[]
    for _ in range(3):
        chain,r=split(chain,a)
        rates.append(sum(m+9*dot(k,k) for k in chain))
        mult*=r
    assert rates==[9+5*m,9+3*m,9+m] and mult==Q(35,324)
    # Time translation gives min(x,1-x)/3 for x=(3h-cut)/h.
    # Integrate each exponential with signed rational endpoints.
    def integral(q,n):
        return sum((-q*h)**j*(1-Q(1,2**(j+1)))/(factorial(j)*(j+1)*(j+2))
                   for j in range(n+1))
    # Two inner ordered intervals. Inverse Laplace residues for three rates.
    low=hi=Q(0)
    for q in rates:
        factor=1/prod(u-q for u in rates if u!=q)
        v=[factor*integral(q,n) for n in (13,14)]
        low+=min(v)
        hi+=max(v)
    # Orbit size; discrete sixth cosine moment and orientation phase.
    orbit={tuple(tuple(s[i]*k[j] for i,j in enumerate(p)) for k in legs)
           for s in product([-1,1],repeat=3) for p in permutations(range(3))}
    assert len(orbit)==24
    phase=Q(1,8)*Q(2,len(orbit))*Q(1,2)*Q(2,2**6)*2*8*20**3
    assert phase==Q(125,6)
    root=isqrt(2*10**60)
    scale=mult*phase/(3*h)
    L=low*scale*root/10**30
    U=hi*scale*(root+1)/10**30
    assert L>Q('.00013994') and U-L<Q('1e-18')
    return L,U,dict(lag_word=early[0],weight=str(weight),split_product=str(mult/weight),
                    rates=[str(k) for k in rates[::-1]],normalized_half_difference=bounds(L,U),
                    raw_half_difference=bounds(L*h*h,U*h*h))


def receipt():
    ref=json.loads((here/'check/reference.json').read_text('utf8'))
    r=ref['reference']['2.974,.824']
    static=json.loads((here/'static/receipt.json').read_text('utf8'))
    floor=Q(static['inherited_floor_used'])
    assert floor==Q('5.4e-6') < Q(static['K00_lower']) and Q(static['O_RMS_upper'])<3400
    H=fixed.mix('2.974','.824',Q(1,3))
    K0=sum(H.values())
    fl,fu=fixed.transfer_interval(H)
    assert fl-K0>Q('8.093e-7') and fu-K0<Q('8.094e-7')
    assert Q(r['finite'][0])<=fu and Q(r['finite'][1])>=fl
    for slot in range(3):
        assert not fixed.kernel('2.974','0','0',slot)
    assert ref['passive_exact_zero']
    w=weights()
    L,U,rates=phase_price(w)
    # Direct test and signed loss test. Neither benefits from the optimistic
    # convention of assigning zero uncertainty to every other bill.
    budget=floor+fu-K0
    assert L>budget and L>fu
    pulse=json.loads((here/'pulse/result.json').read_text('utf8'))
    assert L>Q(pulse['normalized_half_difference_lower'])
    old=json.loads((here.parent/'goal03_final/error_budget.json').read_text('utf8'))
    # An external consistency bound for the whole signed interaction residual.
    info=Q(old['physical_laws']['A']['I_0_ss'][1])
    M=Q(3400)
    corr=info/2
    post=Q(1+isqrt(corr.numerator*10**48//corr.denominator),10**24)
    assert post**2>corr
    direct_max=post*M/h**2
    assert len(w)==60 and all(max(t)<=4 for t in w)
    return dict(physics='INCONCLUSIVE', method='METHOD FAIL: stationary radial pricing of the first omitted insertion',
        gate_D=False,reopen=False, confirmation_opened=False,new_physical_draws=0,
        order={'retained_global_D':2,'first_unresolved_D':3,'raises_per_D_at_most':2,
               'time_translates_and_equal_legs_combined':len(w),'higher_order_attempts':0},
        calibration={'formal_second_order_pass':True,'zero_drive':'exact reversible zero',
                     'K00':bounds(K0,K0),'finite':bounds(fl,fu),'signed_loss':bounds(K0-fu,K0-fl),
                     'reference_interval_width_upper':end(fu-fl,True,29)},
        M1_checkpoint={'units':'expectation divided by h^2 unless marked raw',
            'K00_inherited_lower':end(floor),'signed_loss_center':bounds(K0-fu,K0-fl),
            'direct_center':bounds(fl,fu),'analytic_residual_envelope':upper(w),
            'joint_signed_J_from_inherited_KL':bounds(-direct_max-fu,direct_max-fl),
            'finite_O_over_h2_outer_from_inherited_KL':bounds(-direct_max,direct_max),
            'truncation':'no omitted term outside the exact three-insertion integral',
            'static_functional_K00_minus_H00':bounds(floor-K0,Q('.72')*7**3-K0),
            'static_functional_and_near_propagation_assumed_in_optimistic_test':'zero error as a diagnostic only',
            'allowed_loss_remainder_optimistic_upper':end(budget,True),
            'necessary_far_one_sided_bill_proof':rates,
            'ratio_floor_to_optimistic_loss_budget':end(L/budget),
            'best_possible_guarantee_ceiling_under_zero_other_bills':end(budget-L,True),
            'best_possible_direct_guarantee_ceiling_under_zero_other_bills':end(fu-L,True),
            'actual_signed_residual_point_value':None,'actual_finite_signal_sign':None,
            'new_KL_lower':None,'M_upper':'3400',
            'limited_to':'Independent upper for the far block or symmetric radius for full residual over radial relaxation'},
        sampling={'conditional_static_failure_upper':static['gate_risk_upper'],
                  'new_stochastic_inputs':0,'inherited_law_risk':old['sampling_and_selection'],
                  'conditional_union_via_addition':end(Q(old['sampling_and_selection']['combined'])+
                                                      Q(static['gate_risk_upper']),True)},
        numerics={'new_proof':'fraction arithmetic, exact integer square root, directed decimal endpoints',
                  'additional_floating_allowance_for_new_rational_bounds':0,
                  'historical_conditions':'static/AUDIT.md','precheck_float_only':'check/diagnostics.json'},
        unchanged_information_and_signed_errors_nat=old['physical_laws'])


if __name__=='__main__':
    print(json.dumps(receipt(),indent=2,ensure_ascii=False))
