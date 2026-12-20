"""Reproduce machine-dependent floating comparisons separately from the proof."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from math import fsum
from reference import ROOT,F,H,fac,product,algebra,digits
import hashlib,json,sys
sys.path.insert(0,str(ROOT))
import numpy as np
import TIRG_03_Sigma_check as src

def legacy():
    def negexp(z):
        u=sum((-z)**i/fac(i) for i in range(28))
        return u,u+z**28/fac(28)
    def sine(z):
        u=sum((-1)**i*z**(2*i+1)/fac(2*i+1) for i in range(12))
        return u,u+z**25/fac(25)
    def f(z):
        return tuple(-F('2.2e-5')*a*b for a,b in product(negexp(z),sine(z)))
    t=42*H
    lin=[]; price=[]
    for e1,e2 in product(negexp(t),negexp(2*t)):
        k1,k2=(1-(1+t)*e1)/t**2,(1-(1+2*t)*e2)/t**2
        a1,a2=e1+2*t*k1,2*e2+2*t*k2
        d=a1*k2-a2*k1
        assert d>0
        # Ratios are separately linear fractional, extrema occur at vertices.
        lin.append((2*a1-a2)/(d*H))
        for y1,y2 in product(f(H),f(2*H)):
            price.append((a1*y2-a2*y1)/(d*H**2))
    def enclose(z):
        return digits(min(z)),digits(max(z),True)
    assert min(lin)>8 and max(price)<F('-1.16e-4')
    return dict(linear=enclose(lin),filtered=enclose(price))

def archived():
    def arr(k):
        return np.load(ROOT/'goal03r6'/(k+'.npy'),allow_pickle=False)
    _,w=algebra()
    index=lambda key:sum(d*5**(3-j) for j,d in enumerate(key))
    with np.load(ROOT/'goal03r7/b2.npz',allow_pickle=False) as t:
        zero=-.72*float(H**2)*float(t['triad'][2])
    def dot(vec):return fsum(float(a)*float(vec[index(k)]) for k,a in w.items())
    def mean(name):
        if name in ['joint0','joint1']:
            a=arr(name)
            return [sum(dot(a[:,j,s]) for j in [0,1]) for s in range(3)]
        if name=='flux':
            a=arr(name)
            return [fsum(dot(a[:,j,s]) for j in range(a.shape[1]))/2 for s in range(3)]
        a,b=arr('channels'),arr('uncontracted')
        return [fsum(dot(y[j,:,s]) for y in [a,b] for j in range(y.shape[0]))/2 for s in range(3)]
    tab={}
    for name,z in zip(['joint0','joint1','flux','channels'],[7.84555,6.11204,8.85658,6.17609]):
        p,u,v=mean(name)
        assert abs((v-p)*1e10-z)<.00001
        tab[name]=dict(passive=p,paired5=u-p,paired6=v-p,apparent_loss=(zero-v+p)/float(H**2),
                       passive_fraction=abs(p/(v-p)))
    return dict(leading_raw=zero,frozen_projection=tab)

def run():
    assert __debug__
    ref=json.loads((ROOT/'goal03_sigma/check/reference.json').read_bytes())
    rows=[]
    for k,v in ref['reference'].items():
        m,b=k.split(',')
        spectral=src.spectral_price(src.mix(m,b,F(1,3)))*float(H**2)
        direct=src.direct(float(m),float(b))
        err=lambda x:max(float(abs(F(x)-F(r))) for r in v['raw'])
        width=F(v['raw'][1])-F(v['raw'][0])
        assert width<F('1e-23')
        rows.append(dict(mass=m,beta=b,absolute_difference=abs(direct-spectral),
                    spectral_error_vs_enclosure_display=err(spectral),
                    quadrature_error_vs_enclosure_display=err(direct)))
    return dict(scope='Double diagnostics only except q42 rational bounds',
                numpy=np.__version__,python=sys.version.split()[0],
                old_q42=legacy(),development=archived(),
                max_case=max(rows,key=lambda v:v['absolute_difference']),all_cases=rows)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
