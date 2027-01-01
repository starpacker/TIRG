"""Two scalar readings per record, without recording the orientation bit.

CSV columns t,i,j,c,y,z. Sites are indexed locally, 0 = center, 1..2*d =
neighbors. c is the cosine of the relative angle. Static pairs have t=0.
With --angle30 set c=sqrt(3)/2 on every row.
Dynamic pairs have 0<t<=window. Each stratum needs many records.
"""
import argparse
import json
import numpy as np


def features(y, i, d, sigma):
    """Inverse-probability contributions to three vector basis functions."""
    scale = 1+2*d
    at_center = (i==0)
    return scale*np.column_stack((2*at_center*y, 2*np.where(at_center,2*d,-1)*y,
                                  (8/3)*at_center*(y**3-3*sigma**2*y)))


def statistics(data, d, window, sigma, weights=None, *, angle30=False):
    """Return static Gram and two dynamic matrix rows. Weights support cubature."""
    if not (d>=1 and int(d)==d and window>0 and sigma>0
            and np.isfinite([window,sigma]).all()):
        raise ValueError("bad design")
    data = np.asarray(data, float)
    if data.ndim!=2 or data.shape[1]!=6 or not np.isfinite(data).all():
        raise ValueError("expected finite columns t,i,j,c,y,z")
    t,i,j,c,y,z=data.T
    if np.any((t<0)|(t>window)|(abs(c)>1)) or any(
            np.any((s!=np.floor(s))|(s<0)|(s>2*d)) for s in (i,j)):
        raise ValueError("invalid design labels")
    if angle30:
        if not np.allclose(c,np.sqrt(.75),rtol=0,atol=1.e-7):
            raise ValueError("expected c=sqrt(3)/2 for the two mirrored settings")
        # Current features are twice the first angular harmonic. The
        # Gram target includes a factor 1/2. Replace uniform-axis weight.
        c=np.full_like(c,1/np.sqrt(3.))
    w=np.ones(len(t)) if weights is None else np.asarray(weights,float)
    if w.shape!=t.shape or (w<0).any() or not np.isfinite(w).all():
        raise ValueError("invalid weights")
    left=features(y,i,d,sigma)
    right=features(z,j,d,sigma)
    def moment(mask):
        u=w*mask
        if u.sum()<=0:
            raise ValueError("need both static and moving records")
        return u*(0.5*c/u.sum())
    def matrix(u):
        M=(left.T*u)@right
        return 0.5*(M+M.T)
    G=matrix(moment(t==0))
    u=moment(t>0)
    x=t/window
    rows=[]
    # w(x), dw/dx, d2w/dx2, w(0), dw/dx(0)
    for f,fp,fpp,f0,fp0 in (
          ((1-x)**2,-2*(1-x),2.,1.,-2.),
          (x*(1-x)**2,1-4*x+3*x*x,-4+6*x,0.,1.)):
        rows.append((matrix(u*f),matrix(u*fp),matrix(u*fpp),f0,fp0))
    return G,rows


def recover(G, rows, d, window, *, gram_floor=1.e-10, clock_floor=1.e-10,
            diffusion_floor=1.e-10, cap=None):
    """Fail explicitly on unstable inversion. Thresholds here default to numerical guards.
    For the risk theorem use half the proven class lower bounds and a finite rate cap.
    """
    if not np.isfinite(G).all() or np.linalg.eigvalsh(G).min()<gram_floor:
        raise ValueError("static Gram unstable, no certified estimate")
    theta=np.linalg.solve(G,[1,2*d,4*G[0,0]])
    matrix=[]
    rhs=[]
    for F,P,Q,f0,fp0 in rows:
        matrix.append([-f0-2*(P[0]@theta), theta@F@theta])
        rhs.append(-(fp0*G[0,0]+Q[0,0])/window)
    svmin=np.linalg.svd(matrix,compute_uv=False).min()
    if not np.isfinite(svmin) or svmin<clock_floor:
        raise ValueError("time equations unstable, no certified estimate")
    D,HQ=np.linalg.solve(matrix,rhs)
    if not np.isfinite([D,HQ]).all() or D<diffusion_floor:
        raise ValueError("diffusion estimate below floor")
    b2=HQ/window-D*D
    J=theta@G@theta
    s=2*J*b2/D
    ans=dict(theta=theta.tolist(),D=D,b_squared_raw=b2,entropy_density_raw=s,
             entropy_density=max(0.,s) if cap is None else float(np.clip(s,0.,cap)),
             static_min=np.linalg.eigvalsh(G).min(),time_min=svmin)
    ans['consistent_signs']=bool(theta[0]>0 and theta[1]>=0 and theta[2]>=0 and b2>=0)
    return ans


def bounded_rate(data,d,window,sigma,*,gram_lower,clock_lower,diffusion_lower,cap,
                 angle30=False):
    """Statistical guard for a specified parameter class. The lower bounds
    must be valid population bounds, not estimated from these records.
    """
    bounds=np.asarray([gram_lower,clock_lower,diffusion_lower,cap],float)
    if np.any(bounds<=0) or not np.isfinite(bounds).all():
        raise ValueError("need positive finite design bounds")
    G,rows=statistics(data,d,window,sigma,angle30=angle30)
    try:
        out=recover(G,rows,d,window,gram_floor=.5*gram_lower,
                    clock_floor=.5*clock_lower,diffusion_floor=.5*diffusion_lower,cap=cap)
        rate=out["entropy_density"]
        if np.isfinite(rate):
            return dict(rate=rate,fallback=False)
    except (ValueError,np.linalg.LinAlgError,FloatingPointError):
        pass
    return dict(rate=0.,fallback=True)


def estimate(data,d,window,sigma,weights=None,*,angle30=False,**limits):
    return recover(*statistics(data,d,window,sigma,weights,angle30=angle30),d,window,**limits)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angle30", action="store_true",help="independent fair +/- 30 degree settings")
    parser.add_argument("csv",help="header t,i,j,c,y,z")
    parser.add_argument("--dimension",type=int,required=True)
    parser.add_argument("--window",type=float,required=True)
    parser.add_argument("--noise-sd",type=float,required=True)
    args=parser.parse_args()
    with open(args.csv,encoding="utf-8-sig") as f:
        if f.readline().strip().split(",")!=["t","i","j","c","y","z"]:
            raise ValueError("bad header")
        raw=np.loadtxt(f,delimiter=",",ndmin=2)
    print(json.dumps(estimate(raw,args.dimension,args.window,args.noise_sd,angle30=args.angle30),indent=2,allow_nan=False))
