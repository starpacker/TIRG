"""Independent Gibbs benchmarks for a periodic, interacting O(2) ring.

No trajectory, estimator, random seeds, CSVs or evaluation data are read.
Only the scalar parameters below enter. Use --json for machine-readable output.
"""
import argparse
import json
import numpy as np
from scipy.special import ive

PARAMS = {
    'A': (1.1, .30, .25, .70, .90),
    'B': (.8, .45, .40, .85, .70),
    'C': (1.4, .20, .15, .60, 1.05),
    'D': (1.1, .30, .25, .70, 0.),
}
LENGTHS = (5, 9, 17, 33, 'infinite')
# Radial order, angular cutoff (nonnegative Fourier modes), radial endpoint.
GRIDS = ((16, 5, 4.), (24, 9, 5.), (32, 14, 6.), (48, 20, 7.))


def reference(par, order, max_mode, upper):
    """Angular Bessel blocks, radial Gauss-Legendre, finite trace / Perron limit."""
    mass,kappa,u,diffusion,b = par
    theta = np.array(par[:3])
    r,weights = np.polynomial.legendre.leggauss(order)
    r = upper*(r+1)/2
    weights *= upper*r/2
    # Kernel e^(-V/2) I_l(k rs) e^(-V/2), evaluated by scaled I_l.
    local = mass*r**2/2+u*r**4/4
    q = np.sqrt(weights)*np.exp(-local/2)
    envelope = np.outer(q,q)*np.exp(-kappa*(r[:,None]-r[None,:])**2/2)
    l = np.arange(max_mode+1)
    T = envelope[None,:,:]*ive(l[:,None,None], kappa*np.outer(r,r))
    ev,basis = np.linalg.eigh(T[0])
    psi = basis[:,-1]
    T /= ev[-1]
    ns = range(-max_mode,max_mode+1)
    def matrix_power(j):
        return np.linalg.matrix_power(T,j)
    short = {1:T,2:matrix_power(2)}
    out = {}
    for n in LENGTHS:
        if n=='infinite':
            radial = psi*psi
            def cross(p,j):
                return (r**p*psi) @ short[j][1] @ (r*psi)
        else:
            diag = np.diagonal(matrix_power(n),axis1=1,axis2=2)
            weight = diag[0]+2*diag[1:].sum(axis=0)
            z = weight.sum()
            radial = weight/z
            long = {j:matrix_power(n-j) for j in (1,2)}
            def cross(p,j):
                val = np.zeros_like(T[0])
                for k in ns:
                    if abs(k+1)<=max_mode:
                        val += short[j][abs(k+1)]*long[j][abs(k)]
                return r**p @ val @ r/z
        m2,m4,m6 = (radial @ r**p for p in (2,4,6))
        c1,c2,c3 = cross(1,1),cross(1,2),cross(3,1)
        G = np.array([[m2/2,m2-c1,m4/2],
                      [m2-c1,3*m2-4*c1+c2,m4-c3],
                      [m4/2,m4-c3,m6/2]])
        j_trace = mass+2*kappa+2*u*m2
        j_gram = theta @ G @ theta
        fit = np.linalg.solve(G,[1,2,2*m2])
        out[str(n)] = dict(m2=float(m2),J0=float(j_trace),J_gram=float(j_gram),
                           s=float(2*j_trace*b*b/diffusion),G=G.tolist(),
                           theta_check=fit.tolist())
    return out


def angular_check(par,order=44,angles=40,upper=6.0):
    """Independent polar grid. Direct three-site polynomials, no Bessel or IBP.

    Use t=r^2 for radial quadrature. Apply powers of the full angular trapezoid
    kernel using FFT circular convolution. The two sides of a three-site window
    are summed before the output Gram and force squares are formed.
    """
    mass,kappa,u,_,_ = par
    t,w = np.polynomial.legendre.leggauss(order)
    t = (1+t)*upper**2/2
    w *= upper**2/(4*angles)
    rad = np.sqrt(t)
    a = np.arange(angles)*2*np.pi/angles
    x = rad[:,None]*np.cos(a)
    y = rad[:,None]*np.sin(a)
    # Center angle fixed to 0. Kernel weights include the radial Jacobian.
    v = mass*t/2+u*t*t/4
    edge = ((rad[:,None,None]-x[None,:,:])**2+y[None,:,:]**2)
    cost = (v[:,None,None]+v[None,:,None]+kappa*edge)/2
    s = np.sqrt(np.outer(w,w))[:,:,None]*np.exp(-cost)
    blocks = np.fft.rfft(s,axis=-1).transpose(2,0,1)
    ev,vec = np.linalg.eigh(blocks[0].real)
    blocks /= ev[-1]
    # F(i,center,j) = (f(center,i)+f(center,j))/2, force by direct gradient.
    o = rad[:,None,None]
    z = np.zeros_like(s)
    left = np.array([[o+z,z],[2*(o-x),-2*y+z],[o**3+z,z],
                     [(mass+u*o*o)*o+2*kappa*(o-x),-2*kappa*y+z]])
    def apply(P,A):
        return np.fft.irfft(np.einsum("...ijk,kjl->...ilk",np.fft.rfft(A,axis=-1),P),
                            n=angles,axis=-1)
    outputs={}
    for n in LENGTHS:
        if n=='infinite':
            P = np.zeros_like(blocks)
            P[0] = np.outer(vec[:,-1],vec[:,-1])
        else:
            P = np.linalg.matrix_power(blocks,n-2)
        # Triple weights s(c,i) P(i,j) s(c,j), evaluated by contractions.
        diag = s*apply(P,s)
        norm = diag.sum()
        fst = (left*diag).reshape(4,-1) @ left.reshape(4,-1).T
        snd = apply(P,left*s).reshape(4,-1) @ (left*s).reshape(4,-1).T
        gram = (fst+snd)/(4*norm)
        outputs[str(n)] = (gram[:3,:3],gram[3,3])
    return outputs


def maxdiff(p,q):
    return max(float(np.max(np.abs(np.array(p[n][k])-q[n][k])))
               for n in p for k in ('m2','J0','J_gram','s','G','theta_check'))


def run(par):
    runs = [reference(par,*grid) for grid in GRIDS]
    steps = [maxdiff(p,q) for p,q in zip(runs,runs[1:])]
    final = runs[-1]
    independent = angular_check(par)
    gram_error = max(float(np.max(np.abs(independent[n][0]-r['G']))) for n,r in final.items())
    j_error = max(float(abs(independent[n][1]-r['J0'])) for n,r in final.items())
    residual = max(abs(r['J0']-r['J_gram']) for r in final.values())
    fit_error = max(float(np.max(abs(np.array(r['theta_check'])-par[:3]))) for r in final.values())
    assert max(steps[-1],gram_error,j_error,residual,fit_error)<1.e-8
    return dict(parameters=par,rows=final,successive_grid_changes=steps,
                independent_gram_error=gram_error,independent_force_error=j_error,
                trace_gram_error=residual,coefficient_recovery_error=fit_error)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',action='store_true')
    options=parser.parse_args()
    values={name:run(par) for name,par in PARAMS.items()}
    assert all(v["s"]==0 for v in values['D']['rows'].values())
    assert all(r['J0']==values['D']['rows'][n]['J0'] for n,r in values['A']['rows'].items())
    if options.json:
        print(json.dumps(dict(grids=GRIDS,results=values),indent=2,allow_nan=False))
    else:
        for name,data in values.items():
            print(name,"N        <r^2>             J0               density")
            for n,r in data['rows'].items():
                print("%-9s %.13f   %.13f   %.13f"%(n,r['m2'],r['J0'],r['s']))
            for k,v in list(data.items())[2:]:
                print(k,np.array(v))
        print("PASS: independent angular grid, Gram, local force, Hessian and static inversion")
