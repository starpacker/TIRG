"""Independent population obstruction for the two-record conditional refresh.

No latent paths or random draws. Run from any directory with Python and mpmath.
The two records in the derivation are independent integration variables.
All output endpoints are decimal strings rounded outwards. Inputs from the
previous checkpoint remain conditional, in particular TV and Q. This is a
bound on a particular certificate, never a lower bound on the physical KL.

Let g1,g2 be the unit-peak noise likelihoods of forward and reverse records.
Use their average for a refresh from the product prior, and H=(g1-g2)/(g1+g2).
Conditional on y this gives K=(1-a)I+a Pi, a=m/gmax. For any p(1)=1,
V=x+p(1-a)(H-x). Put h2=E(H^2|y). The conditional second moment is
x^2+(h2-x^2)p^2 >= h2 min(1,p^2). Squaring and using Jensen gives a fourth
moment cost at most twice the integrated deficit 1-h2 when taking lower
bounds. Integrating the harmonic mean via the geometric mean gives
E(1-H^2)<= E exp(-||mu1-mu2||^2/8). Holder across five frame pairs reduces
this to six-dimensional kernels exp(-5||d||^2/8). For each clipped path
marginal the density relative to passive Gibbs has squared L2 norm <=e^1.1.
Thus the squared Lebesgue L2 norm is at most e^1.1 times the peak bound on
the passive density. Translation and Cauchy bound each pair integral by this
quantity times (8 pi/5)^3. Transfer both whole records only once.

Write U=-log(a), mu=law_m(U), F(u)=vol(U<=u), h=gmax e^-u F. Then
h(u)=integral_{s<=u} exp(s-u) mu(ds) <=1. The Gaussian mixture has
Hess U<=I and U>=0, so |grad U|<=sqrt(2U). Coarea and isoperimetry give
dmu >= c exp(-u/30) h^(29/30) du/sqrt(2u) with c=30/(2^15 15!)^(1/30).
Use h^(29/30)>=h and Tonelli, keeping only u in [s,s+10]. For j=2 or 4,
the inner integral is at least 1/(jn/2+1)^2-exp(-10), by v=exp(s-u).
Indeed normalize Q(v)=p(1-exp(-s)v) by its sup on [0,1], at least 1.
For the normalized Q^(j/2) with sup one, shifted orthonormal Legendre
polynomials bound the squared evaluation norm by (jn/2+1)^2. This works
with arbitrary finite real coefficients, including very large ones.

Two independent controls of the resulting E_m f(U) are supplied below,
f(s)=exp(-(s+10)/30)/sqrt(2(s+10)). The ball control uses Jensen in time
on the exponential of the sum of squared whitened frames, the six-dimensional
chi-square Chernoff bound, then Cauchy for the clipped likelihood and TV.
The other uses log E_m f >= E_R log f - D(R||m) >= log f(E_R U)-D(R||m)
for the reversible passive movie R. Here E_R U = h_diff(R)+log gmax+D.
Gibbs is a centered Gaussian of precision Q times an even log-concave tilt.
Along any unit-variance Gaussian direction the projected tilt is even
log-concave by Prekopa, hence decreases with absolute value. Absolute moments
are dominated by Gaussian moments. Cubic symmetry bounds the Gaussian
variance of any directional spatial derivative by 122/3. Averaging its fourth
moment over directions gives E||grad phi||^4 <= 5*122^2/3, pointwise.
Projection contracts L2. The 64 shifted Gaussian proposals, including all
rejections via the common gate, then give D by the chain rule and contraction.

For the optional narrower family of B trials odd both in time and in the
whole field, e.g. all closed triples, sign reversal relates the two forward
means and preserves the second moment. With x_S the sign posterior, m_S the
forward sign mixture, complete the square to get
Lf <= 2 E_{m_S} x_S^2 <= 4 JS(S;Y) <= 4 kappa.
See goal03r4_next/joint_fiber/PROOF.md and fifth_bounds.py. This limit
does not apply to a trial containing a field-even preparation power term.
"""
import itertools
import json
import math
import re
from pathlib import Path
from decimal import Decimal
from mpmath import iv

iv.dps = 55
R = iv.mpf
exp, sqrt, log = iv.exp, iv.sqrt, iv.log
folder = Path(__file__).resolve().parent
old = folder.parents[1] / "goal03r4_next"


def load(name):
    return json.loads((old / name).read_text(encoding="utf8"), parse_float=str)


def endpoint(x, upper=False):
    assert x >= 0
    z = x * 10**19
    units = int(z.b) + 1 if upper else int(z.a)
    return format(Decimal(units).scaleb(-19), "f")


def up(x):
    return endpoint(x, True)


def run():
    assert __debug__
    noise = [R(v)+R(["-3e-18","3e-18"]) for v in load("baseline.json")["development"]["camera_noise"]]
    frozen = load("fifth_bounds.json")
    joint = frozen["joint"]
    odd_B = 4*R(frozen["B_drive_information_upper"])
    assert odd_B < 2*R(joint["channels"]["B"]["Q_upper"])
    q = (10, 19, 46)
    V = R(135)
    assert all(1 + 1/(v*k) < V for v, k in zip(noise, q))
    shells = [sum(x*x for x in k) for k in itertools.product(range(-3, 4), repeat=3)]
    shells = [n for n in shells if n <= 9]
    assert len(shells) == 123
    variance = sum(1/(R("1.6")+9*n) for n in shells)
    ratio = exp(R(".54") - R(".3")*variance + variance**2/8)
    assert ratio < R("3.5")
    tv_line = (old/"b_time/transfer.txt").read_text(encoding="utf8")
    tv_raw = re.search(r"TV and physical readout fee \[([0-9.]+), ([0-9.]+)\]", tv_line)
    tv = R("1e-8")
    assert tv_raw and R(tv_raw[2]) < tv
    jacobian = math.prod(v*(k+R(".6")) for v, k in zip(noise, q))
    overlap = R("3.5") * exp(R("1.1")) * jacobian * (R(4)/5)**3 + 2*tv
    assert overlap < R("4e-6")
    c = 30 / R(2**15 * math.factorial(15)) ** (R(1)/30)
    radius, B = R(150), R(120)
    z = radius**2/(5*V)
    assert z > 6
    chi = (z/6)**3*exp((6-z)/2)
    outside = sqrt(R("3.5")*exp(R("1.1"))*chi) + tv
    sparse = exp(-B)*radius**30 / (2**15*math.factorial(15))
    bulk = 1 - outside - sparse
    assert bulk > R(".9")
    d = R(64)*R(".001")*R(".02")**2/4 * 5*122**2/3
    assert d < R(".16")
    D = R(".16")
    umean = 15*(1+log(V)) + D

    def f(s):
        return exp(-(s+10)/30)/sqrt(2*(s+10))

    methods = {"ball": c*bulk*f(B), "reverse_relative_entropy": c*exp(-D)*f(umean)}
    out = dict(scope="two-record refresh, fixed coefficients, per-arm raw certificate",
               inherited_joint_failure_upper=joint["failure_union_upper"],
               inputs="baseline noise, b_time transfer TV, joint JS/Q and I at 2d2c700",
               dependent_on="inherited cap event, selection and numerical guards",
               static_ratio_upper=up(ratio), joint_record_overlap_upper=up(overlap),
               whitened_tail_upper=up(outside), low_density_in_ball_upper=up(sparse),
               bulk_lower=endpoint(bulk), passive_to_m_KL_upper=up(d),
               passive_mean_U_upper=up(umean), methods={})
    for label, prefactor in methods.items():
        table = {}
        for n in (0, 1, 2, 4, 8):
            second = prefactor*(R(1)/(n+1)**2-exp(-10)) - overlap
            fourth = prefactor*(R(1)/(2*n+1)**2-exp(-10)) - 2*overlap
            if n == 0:
                second, fourth = 1-overlap, 1-2*overlap
            assert fourth > 0 and second > 0
            width, intersected = R(0), R(0)
            row = dict(EV2_lower=endpoint(second), EV4_lower=endpoint(fourth),
                       fourth_fee_lower=endpoint(129*fourth))
            for arm, k in zip("AB", (1, 2)):
                ch = joint["channels"][arm]
                Q = R(ch["Q_upper"])
                assert Q/2 + Q**2/12 + Q**3/30 >= R(ch["JS_upper"])
                cap = min(2*Q, R(ch["I"][1]))
                gap = 129*fourth + max(R(0), 2*second-cap)
                width += k*log(1+gap/cap)
                intersected += k*log(min(1+gap/cap, R(ch["I"][1])/cap))
                row[arm] = dict(optimistic_Lf_upper=up(cap), raw_gap_lower=endpoint(gap),
                                raw_above_old_upper=bool(129*fourth > R(ch["I"][1])))
            assert width > log(R(10))/R("7.2")
            row["raw_WR_lower"] = endpoint(width)
            row["old_intersection_WR_lower"] = endpoint(intersected)
            # Even granting perfect A, using only the B field-odd trial
            # and intersecting the new and old uppers leaves this width.
            b_old = R(joint["channels"]["B"]["I"][1])
            odd_wr = 2*log(min(1 + 129*fourth/odd_B, b_old/odd_B))
            assert odd_wr > log(R(10))/R("7.2")
            row["B_field_odd_Lf_upper"] = up(odd_B)
            row["B_field_odd_intersection_WR_lower_perfect_A"] = endpoint(odd_wr)
            table[str(n)] = row
        out["methods"][label] = table
    assert all(out["methods"]["reverse_relative_entropy"]["8"][a]["raw_above_old_upper"]
               for a in "AB")
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
