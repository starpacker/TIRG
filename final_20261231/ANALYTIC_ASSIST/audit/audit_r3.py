"""Independent rational reduction of the R3 receipts. Read-only. No sampling."""
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys

def require(statement, label):
    if not statement:
        raise ValueError(label)

def root(x):
    """Upper sqrt on a 10^-50 grid, computed solely with integer arithmetic."""
    y = Q(x) * 10**100
    k = isqrt(y.numerator // y.denominator)
    return Q(k + int(k*k < y), 10**50)

def read(base, suffix):
    return json.loads((base / (suffix + '.json')).read_bytes())

def verify(repo):
    base = Path(repo)/'goal03_dynamic'
    def data(s):
        return read(base, 'density_' + s)
    direct = base/'steady_order_20261227'/'tirg-direct-rank-20261227'
    cert = direct.parent/'tirg-certificate-20261226'
    plan = read(direct,'PLAN')
    require(plan['N']==plan['blocks']*plan['rows_per_block']==6291456, 'reference count')
    old = read(direct,'FINAL_JOINT_PRICE')
    new = read(direct,'joint_terminal_third_tail_price')
    for path in ['FINAL','audit/INDEPENDENT_FINAL']:
        table = read(direct,path)
        require([v['arm'] for v in table]==[0,1], 'arm order')
        for row,s in zip(table,old['tail_moments_upper'],strict=True):
            require(Q(row['inside'])+Q(row['outer']) <= Q(row['S_upper']) <= Q(s), 'rank cap')
    # Use the upstream covariance caps, not the already repriced x or history.
    a,b = map(Q,old['conditional_covariance_at_1_3'])
    joint = read(cert,'third_camera_joint_moment')
    delta = Q(joint['muL4'])
    # The displayed Gaussian moments are rounded separately. Use the
    # upstream L4 certificate as supplied, plus an independent fallback cap.
    g4,g8 = map(Q,[joint['gamma4'],joint['gamma8']])
    check_delta = root(root(g4 + Q(data('mark_center/mass_checked')['sigma'])*root(g8)))
    require(max(delta,check_delta)<Q('.068346478'), 'direct L4')
    d = root(Q('.008325572125495410659')**2/3)
    now = Q(data('static_lift/checked')['A']['current_only'])
    def rate(dl):
        x = root(root(a)/125)*(root(root(b))+dl)
        return now + x*x/2 + 4*x*d/3 + d*d
    tail = read(cert,'third_tail_reprice')
    require(set(tail)=={'.36','.38','.40','.44'}, 'posterior cuts')
    def price(k,dl=delta,fee='tail_rate'):
        t=tail[k]
        return Q('.016')*(Q(t['JS'])*rate(dl)+Q(t[fee]))
    for k in tail:
        require(price(k)<=Q(new['cuts'][k]), 'new price '+k)
        require(price(k,fee='old_tail_rate')>Q(plan['target_B_lower']), 'old price '+k)
    require(Q(new['upper'])==min(map(Q,new['cuts'].values()))==Q(new['cuts']['.40']), 'cut minimizer')
    # Rebuild B directly from the negative norms, physical energy, motion and
    # single-edge prices; summed printed caps need a fresh outward rounding.
    lag = data('tri_lag/exact')
    energy = Q(data('tri_velocity/energy')['energy'])
    penalty = root(energy*sum(Q(x)**2 for x in lag['negative']))
    loss = penalty + Q(data('tri_reverse/checked')['micro'])+Q(lag['source'])+Q(lag['weight'])
    L = (Q(lag['center'][0])-loss)/250000000
    H = (Q(lag['center'][1])+loss)/250000000
    check = data('tri_sharp/checked')
    R = (Q(check['forward2'])*Q(check['reverse2']) + Q(check['forward4'])*Q(check['rev_error']))
    M = (Q(check['one_martingale'])+Q(check['one_cross']['within'])+3*max(R,Q(check['pair'])))/4 + Q(check['sensor'])
    B = data('tri_sharp/bound')
    require(L>=Q(B['mean_lower'])>0 and H<=Q(B['mean_upper']), 'mean')
    def posterior(m):
        z=L**2/m
        require(0<z<1,'posterior witness')
        return 2*sum(z**n/(2*n-1) for n in range(1,6))
    lb=Q(B['KL_lower'])
    require(posterior(Q(B['M2']))>=lb==Q(plan['target_B_lower'])==Q(new['B_lower_nat']), 'B from certified second moment')
    upper, lower = Q('50.166842e-6'),Q('50.730700e-6')
    require(max(price('.40',max(delta,check_delta)),Q(new['upper']))<=upper<lower<=min(lb,posterior(M)), 'outward ranking')
    require((lb-Q(new['upper']))*10**6==Q('.563858885258152027'), 'displayed gap')
    print('R3 conditional receipt replay PASS. Old posterior prices fail at all four cuts.')
    print('Outward in micro-nats: A <= 50.166842 < 50.730700 <= B. Gap >= 0.563858.')
    return upper,lower,L,H,M

def repo_root():
    if len(sys.argv)>1:
        return Path(sys.argv[1])
    return next(p for p in Path(__file__).resolve().parents if (p/'goal03_dynamic').is_dir())

if __name__=='__main__':
    verify(repo_root())
