"""B at fixed h. Verify calibrated variances, separate visible projected energy,
and contract the central conditional OU increments before the remainder.
No random draws. Run in a fresh interpreter.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction as F
from math import factorial
from zipfile import ZipFile
from io import BytesIO
import json, sys
import numpy as np

here = Path(__file__).resolve().parent
root = here.parents[1]
sys.path.insert(0, str(here))
import second
from second import b, read
assert __debug__ and second.here == here
rt, out, I, h, K, P, old = b.rt, b.out, b.I, b.h, b.K, b.P, b.old

def calibration():
    base = json.loads((root/'goal03r4_next/baseline.json').read_bytes(), parse_float=F)
    var = base['development']['camera_noise']
    # Only the calibration arrays are accessed. The three shells retain their order.
    with np.load(root/'out/steady/anchor.npz', allow_pickle=False) as z:
        va = [F.from_float(float(x)) for x in z['var']]
    with ZipFile(root/'archive/TIRG_Phase03_Fixed_Drive_Closeout.zip') as z:
        with np.load(BytesIO(z.read('refresh_audit/projected_tree/FROZEN.npz')),
                     allow_pickle=False) as x:
            vf = [F.from_float(float(y)) for y in x['camera_var']]
        assert 'np.sqrt(s/2)*(rng.normal(size=film.shape)+1j*rng.normal' in z.read(
            'src/posterior_smoothing.py').decode()
    pad = F('3e-18')
    assert K == (9,18,45) and h == F('.004')
    assert len(va) == len(vf) == len(var) == 3
    for a,f,n in zip(va,vf,var):
        assert abs(a-f) <= F('2e-18') and max(abs(a-n),abs(f-n)) <= pad
        assert 0 < n+pad < old.nu
    return [n+pad for n in var]

def projected():
    # v = U + T, E v.T = 0. Project on the union of the three full shells.
    t = F(read('local_residual/paired')['norm_upper'])
    V = F(read('channel/rescale')['full']['upper'])
    sh = read('vis_flow/visible')['shell']
    S = [F(sh[str(k)]['upper']) for k in K]
    H = sum(S) + t*rt(V)
    assert 0 < H < b.e.H[2]
    # Separate marginal prices for sensor increments only.
    c = [rt(min(S[i]+t*rt(V), (rt(S[i])+t)**2)/b.n[i]) for i in I]
    return H,c

def decay(z, integrated=False):
    assert 0 < z < 1
    def part(n):
        return sum((-z)**j/factorial(j+int(integrated)) for j in range(n+1))
    return part(15),part(14)

def sensor(nu,c2):
    import sympy as sy
    # Conditional means, linear and quadratic terms from a noisy leg at one frame.
    a,b1,c,u,v,x,y,r,s = sy.symbols('a b c u v x y r s')
    def side(X,Y):return a*X*v+b1*Y*u-c*X*Y
    assert sy.expand(side(r*u+x,s*v+y) - ((a*r+b1*s-c*r*s)*u*v
              +(a-c*s)*v*x+(b1-c*r)*u*y-c*x*y)) == 0
    e = b.e
    w, A = old.w, e.A
    qh = [(F('2.974')+k)*h for k in K]
    rho = [decay(q) for q in qh]
    d = [h*decay(q,True)[1] for q in qh]
    var = [2*h*decay(2*q,True)[1] for q in qh]
    m4 = [rt(2*v*v,4) for v in var]
    costs = b.read('force_review/high2')
    D = [rt(F(costs[str(k)]['4'][0]),4) for k in K]
    one = two = three = F()
    rows = []
    for i in I:
        j,l = (t for t in I if t!=i)
        pair = b.pair(i,4)
        cj = max(abs(a-c*s) for a,c,s in product(w[j],w[i],rho[l]))
        cl = max(abs(a-c*r) for a,c,r in product(w[l],w[i],rho[j]))
        center = max(abs(a*r+b*s-c*r*s) for a,b,c,r,s in
                     product(w[j],w[l],w[i],rho[j],rho[l]))
        # Conditional martingale terms are centered. The middle frame cancels
        # the two deterministic terms and has two independent innovations.
        G = cj**2*P[l]*var[j]+cl**2*P[j]*var[l]+A[i]**2*var[j]*var[l]
        def error(sign):
            def force(k):return d[k]*(D[k]+2*sign*e.c(k,4))
            f,g = force(j),force(l)
            return (cj*f*b.mode(l,4)+cl*g*b.mode(j,4)
                    +A[i]*(f*m4[l]+g*m4[j]+f*g))
        plus,minus = error(0),error(1)
        base = rt((center*pair)**2+G)
        start,end,mid = base+plus,base+minus,rt(2*G)+plus+minus
        # Original deterministic alternatives, at the new velocity prices.
        diff = lambda k,l: old.absolute([int(t==k)-int(t==l) for t in I])
        z = e.z
        x0 = A[i]*pair+(A[j]+A[l])*b.mode(j,4)*b.mode(l,4)
        x1 = 2*b.lam[i]*pair+A[j]*z(l,4)*b.mode(j,4)+A[l]*z(j,4)*b.mode(l,4)
        y0 = (A[i]+A[j])*z(j,4,2)*b.mode(l,4)+(A[i]+A[l])*z(l,4,2)*b.mode(j,4)
        y1 = (diff(i,j)*z(j,4,2)*b.mode(l,4)+diff(i,l)*z(l,4,2)*b.mode(j,4)
              +2*A[i]*z(j,4)*z(l,4))
        first,last,middle = min(start,x0,x1),min(end,x0,x1),min(mid,y0,y1)
        one += nu[i]*(first**2+last**2+3*middle**2)
        # Adjacent pair of noisy legs, i the unobserved clean factor.
        def inc(t):return old.brown(2,t)+h*t*c2[i]
        side2 = diff(j,l)**2*P[i]+A[j]*A[l]*inc(1)**2
        two += nu[j]*nu[l]*(A[i]**2*(2*P[i]+3*inc(2)**2)+8*side2)
        three += nu[i]*nu[j]*nu[l]*8*A[i]**2
        rows.append(dict(center=out(center),G=out(G),plus=out(plus),minus=out(minus),
                         direct=list(map(out,[min(x0,x1),min(y0,y1)])),
                         selected=list(map(out,[first,last,middle]))))
    return [one/32,two/32,three/32], rows

def run():
    nu = calibration()
    base = second.run()
    assert json.loads(json.dumps(base)) == read('paired_caps/witness')
    H,c2 = projected()
    # Only the low-order constants in the observed velocity inequality may
    # change. The full-field Lyapunov and curl iteration must remain intact.
    b.e.H[2] = H
    b.e.c.cache_clear()
    L,D,U,choices = b.ou()
    angular,mixed,C,_ = b.angular()
    R = min(*mixed,min(angular)+C)
    noise,rows = sensor(nu,c2)
    M = (L+D+U+R)**2+sum(noise)
    assert M < F(base['M2']) and old.mean == F('1.329436915e-6')
    return dict(base,noise_upper=list(map(out,nu)),shell_H2=out(H),
                marginal_v2_norm=list(map(out,c2)),drift=choices,
                angular=list(map(out,angular)),mixed=list(map(out,mixed)),
                increment=out(C),ou_clean=list(map(out,[L,D,U,R])),
                sensor=list(map(out,noise)),sensor_details=rows,
                M2=out(M),KL_lower=out(2*old.mean**2/M,True))

if __name__=='__main__':print(json.dumps(run(),indent=1))
