"""Full physical B velocity test at the original h, with the visible J coefficients."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_tri_lag'))
import runpy,types
p=types.SimpleNamespace(**runpy.run_path(str(here.parent/'density_tri_lag/price.py')))
import tri_source as base
from fractions import Fraction as F
from collections import Counter
import numpy as np
def read(path):return json.loads((here.parent/(path+'.json')).read_bytes())
a=list(map(F,read('density_tri_visible/marked')['factors']))
t=[x/2 for x in a]
h=F(1,250)
gain=2
old=base.time
def time(i):
    alpha,beta,K,_=old(i)
    negative=sorted(-t[i]*x/(gain*h) for x in K)
    assert all(abs(v)<1 for v in negative)
    return alpha,beta,K,negative
def proposal():
    # Solve only in degree <= 5. The sixth and seventh output rows enter p.cost.
    trial=p.gr.solve(p.gr.st.Matrix())
    P=Counter()
    for i,Q in enumerate(base.steady()):
        _,_,_,(l,r)=time(i)
        w=F(-round((l+r)*gain*10**15/2),10**15)
        for k,y in Q.items():P[k]+=float(w*y)
        with p.gr.library('../density_phase_lag/shift')as lib:
            keys,values,n=base.one(lib,i)
        tmp=Counter()
        for k,v in zip(keys,values):
            if k>=6<<56:break
            tmp[base.st.decode(int(k))]+=float(2*w)*int.from_bytes(v.tobytes(),'little',signed=True)/2**58
        P.update(tmp)
        print(i,len(P),trial(tmp)[0],flush=True)
        del keys,values
    mean,y=trial(P)
    print(mean,max(abs(y)),flush=True)
    assert len(y)==11592
    with (here/'trial.npz').open('xb')as f:np.savez(f,c=y)
def cost():
    with np.load(here/'trial.npz',allow_pickle=False)as f:x=f['c']
    assert x.shape==(11592,)and x.dtype==np.float64
    x=np.r_[x/gain,np.zeros(177558-len(x))]
    base.time=time
    try:cert=p.cost(x)
    finally:base.time=old
    for i,d in enumerate(cert['terms']):
        alpha,beta,K,_=old(i)
        assert abs(F(d['weight'],d['level']))<1
        assert all(abs(t[i]*u/(gain*h)-F(d['weight'],d['level']))<F('1e-15')for u in K)
    cert['gain']=gain
    return cert
if __name__=='__main__':
    if '--propose'in sys.argv:proposal()
    res=cost()
    print(json.dumps(res,indent=1))
    if '--store'in sys.argv:
        with (here/'price.json').open('x')as f:json.dump(res,f,indent=1);f.write('\n')
    else:assert res==read('density_tri_velocity/price')
