"""Simultaneous inequalities for every raw odd weight in the A/B families."""
import csv
from fractions import Fraction as F
from math import factorial, prod
from certificate import here, src, R, sqrt, exp, ln, edge, up, interval, load, json


def evaluate():
    p3 = here.parent/'goal03r3'
    clock = (p3/'stacked_clock/intervals.txt').read_text(encoding='utf8')
    assert 'active t, log cost lower 36 84.265' in clock
    assert 'passive t, negative log, round 36 225.771' in clock
    assert (sqrt(R('225.7'))-6)**2 > 81
    # Use single-boundary 81 instead of the stacked cost, for independence.
    base = load('baseline.json')['development']
    noise = [R(d)+R(['-3e-18','3e-18']) for d in base['camera_noise']]
    q = [10,19,46]
    ratio = R('.001')*R('.02')**2/4*9*9**4*24
    r = 1+R('1.1')*ratio
    assert r < R('1.156')
    p = 16
    en = R(123+4*(p-1))
    for _ in range(64):
        en = r*en+R('5.5')*(123+2*(p-1))+p
    high = 46*sqrt(24*en)+2*32
    assert high < R('7e6')
    # Unit variance complex Gaussian noise, T = |Y|^2 / (1/q + nu).
    cutoff = 160
    tailcosts = {}
    receipt = load('fifth_bounds.json')
    kappa = R(receipt['B_drive_information_upper'])
    for channel,indices in [('A',[0,2,1,1]),('B',[0,1,2])]:
        d = len(indices)
        core = exp(R('.55'))*sqrt(R(factorial(2*d)))
        tv = R('6.422e-9')*cutoff**d
        sum_gamma = sum(R(cutoff)**j/factorial(j) for j in range(2*d+1))
        tail = exp(R(36))*sqrt(exp(R(-cutoff))*factorial(2*d)*sum_gamma)
        large = exp(-R(81)*(1-R(d)/32))*high**d
        assert large < R('.001') and tail < R('1e-8')
        value = core+tv+tail+large
        diag = prod(1/R(q[i])+noise[i] for i in indices)*value
        sensor = prod(noise[i] for i in indices)/2
        z = receipt['joint']['channels'][channel]
        cap = R(z['Q_upper']) if channel=='A' else 2*kappa
        # Optional, sharpen the leverage bound using the signed response.
        obs = R(z['trial']['observable_mean_lower'])
        mom = R(z['trial']['observable_second_upper'])
        normball = R(z['residual_upper'])
        tailcosts[channel] = dict(degree=d, dim=375 if channel=='A' else 125,
            normalized_2d_moment_upper=dict(H055_core=up(core),tv_on_bounded=up(tv),
            readout_tail_L_le_36=up(tail),clock_tail=up(large),sum=up(value)),
            raw_monomial_second_upper=up(diag), pure_noise_Gram_lower=edge(sensor),
            b_abs_upper_per_unit_l1=up(sqrt(cap*diag)),
            mixed_odd_b_is_zero=True,
            abs_Gij_upper=up(diag), leakage_abs_per_unit_l1_for_x_minus_fixed_f=up(sqrt(normball*diag)),
            directional_b_squared_over_G_upper=up(cap),
            fixed_observable_b=interval(obs,sqrt(cap*mom)),
            fixed_observable_second=interval(obs**2/cap,mom))
    with (here/'ou_weights.csv').open(encoding='utf8') as f:
        w = {tuple(map(int,k)):F(a) for *k,a in list(csv.reader(f))[1:]}
    assert len(w)==375
    one = sum(abs(x-w[4-i,4-j,4-l,4-k])/2 for (i,j,k,l),x in w.items())
    l1 = R(one.numerator)/one.denominator
    C = tailcosts['A']
    # Use only independent pure noise here, no reliance on the 167 refusal constant.
    n = sum((x-w[4-i,4-j,4-l,4-k])**2*(1+(k==l))/4 for (i,j,k,l),x in w.items())
    low = R(C['pure_noise_Gram_lower'])*n.numerator/n.denominator
    mx = l1*R(C['b_abs_upper_per_unit_l1'])
    table = receipt['joint']['channels']
    u = l1**2*R(C['raw_monomial_second_upper'])
    B = R(table['B']['I'][1])
    return dict(law='discrete startup, raw odd weights. Bounds, not estimated entries.',
        V_16_upper=up(en), normalized_power_32_upper=up(high), families=tailcosts,
        A_odd_CSV=dict(l1_upper=up(l1), second=interval(low,u), forward_mean=interval(-mx,mx),
        normalized_abs_mean_over_rms=up(sqrt(R(table['A']['Q_upper']))),
        normalized_abs_residual_projection_over_rms=up(sqrt(R(table['A']['residual_upper'])))),
        B_field_odd_only=dict(kappa_upper=up(kappa), Lf_ceiling=up(4*kappa),
        old_B_upper_even_with_exact_A_WR_floor=edge(2*ln(B/(4*kappa)))))


if __name__ == '__main__':
    print(json.dumps(evaluate(),indent=2))
