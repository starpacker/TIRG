"""Separate exact checks follow this proposal. Optimize the cost near the spectral cutoff."""
from potential import *
from scipy.optimize import minimize
def pars(p):
    k,lam,B,z,corr=p
    b=1+round(B,8)
    # Keep the pure-k^2 condition just saturated.
    return dict(kappa=round(k,8),lam=round(lam,8),b=b,L=round(b/(b-1),8),center=round(z,8),
                corr=round(corr,8),charge=4,weight=0,action=35)
def price(p):
    try:
        arg=pars(p)
        I=trial(n=60,iter_max=14,verbose=False,**arg)[1]
        return I*(1-arg['lam']/2)+144*arg['lam']/2
    except (AssertionError,TypeError,ValueError):return 1.e5
def main(steps):
    opt=minimize(price,[3.15,1.33,.59,.77,-.156],method='Nelder-Mead',
       bounds=[(.2,8),(.8,1.7),(.2,2),(-1,3),(-.55,.4)],
       options=dict(maxiter=steps,xatol=1.e-4,fatol=.00001))
    return pars(opt.x)
if __name__=='__main__':
    if '--solve'in sys.argv:print(json.dumps(main(95),indent=1))
    else:
        candidate,cap,_=trial(n=280,iter_max=21,verbose=False,**json.loads((home/'choice.json').read_bytes()))
        print('projected',cap,file=sys.stderr)
        print(json.dumps(candidate,indent=1))
