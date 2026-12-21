"""Floating probes of compensated spline inequalities. No acceptance via this script."""
from pathlib import Path
import sys,json,numpy as np
base=Path(__file__).resolve().parent
source=base.parent/'density_compensate'
def trial(h,a):
    text=(source/'potential.py').read_text(encoding='utf8')
    text=text.replace('const=(M*y*d','const=(2*first(x)+M*y*d').replace('v=(dp','v=(2*second(x)+dp')
    text=text.replace('theta[-1]=10000','theta[-1]=1.e6')
    ns={'first':h,'second':a,'__file__':str(source/'potential.py')}
    exec(compile(text,'modified.py','exec'),ns)
    return ns['trial']
def candidate(h,a,lam=1.26462075,n=90,it=14):
    t=trial(h,a)
    inputs=json.loads((source/'choice.json').read_bytes())
    inputs['lam']=lam
    return t(n=n,radius=16,verbose=False,iter_max=it,**inputs)
if __name__=='__main__':
    for h,a in [(0,0),(.05,0),(.1,0),(.12,0),(.14,0),(.16,0),(.18,0),(.2,0),(0,.05),(0,.15),(0,.3)]:
        try:
            par,cost,_=candidate(lambda x:h*x**4,lambda x:a*x*x)
            print(h,a,cost,cost*(1-float(par['lam'])/2))
        except (AssertionError, TypeError, ValueError):print(h,a,'failed')
