"""Independent shell and nonlinear price checks from saved masses and decimal inputs."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import json
from itertools import permutations,product
from math import comb
getcontext().prec=70
root=Path(__file__).resolve().parents[1]
def read(key):
    return json.loads((root/(key+'.json')).read_bytes())
def verify_shell():
    a,b=[read('density_'+n+'/bins')for n in ('history_shell','hodge_product')]
    assert a['counts']==b['counts'] and a['scale']==b['scale']==2**52
    for d,layer in enumerate(a['bins']):
        old={tuple(p):m for p,m,n in b['bins'][d][-1]}
        now={tuple(p):m for p,m,n in layer[-1]}
        assert set(now)<=old.keys()
        for p,m in old.items():
            n=len({tuple(x*y for x,y in zip(r,s))for r in permutations(p)for s in product((-1,1),repeat=3)})
            w=24//n if sum(i*i for i in p)in(1,2,5)else 0
            # integer upper division on each input and final multiplicity
            diff=w*m-now.get(p,0)
            assert 0<=diff<=(d+1)*a['counts'][d][0]*3*w
        for j,row in enumerate(layer):
            assert sum(m for p,m,n in row)==comb(d,j)*sum(now.values())
            for p,m,n in row:
                # new <= 4 times the unweighted integer upper
                assert m<=4*next(x for s,x,k in b['bins'][d][j]if s==p and k==n)
def prices(rows,fees,cam):
    w=fees['width']
    par=read('density_history_shell/joint')['norm']
    Z,p,L,V=[D(par[k])for k in ('Z','P4','Q2','Q4')]
    M,N=map(D,fees['matrix'])
    st=read('density_static_lift/checked')[cam]
    shift,J,j2,g=[D(st[k])for k in ('nonJ_rms','Jv','J2_lower','gradient_charge')]
    sq=D.sqrt
    T=D('.016')
    e=D('1e-20')
    # Check the selected curve without optimizing over integer caps.
    for item in [fees['best']]:
        assert item['alpha']=='0'
        k=D(item['cap'])
        assert k>=8
        X=sq(M)*sq(T/2)*(sq(N)+2*p)
        def integral(a):
            return sum(x*y/(1+r+u)for r,x in a for u,y in a)
        for i in range(w):
            z=Z*sq(D(i+1)/w)
            d=Z*sq(D(w-i)/w)+L
            u=shift+z/2
            now=min(2*J-j2+g+u*u,((u+sq(4*J+u*u))/2)**2)
            y=k*d*sq(T/2)+(M/k)**2/(D('14.827')*X)
            pos=integral([(D(1)/2,X),(D(1)/6,y)])
            neg=integral([(D(1)/2,X),(D(0),d)])
            assert now+(pos+neg)/2<D(item['total'])+e
        z=read('density_tail_transport/checked')[rows['cut']]
        assert abs(T*(D(z['J'])*D(item['total'])+D(z['tail_rate']))-D(rows['KL_upper']))<e
def verify():
    verify_shell()
    m=read('density_history_shell/movie')
    r=read('density_history_shell/joint')['result']
    for cam in 'AB':
        prices(m['fees'][cam],r[cam],cam)
    A,B=[list(map(D,m['camera_KL_nats'][k]['I_0_ss'])) for k in 'AB']
    lo,hi=map(D,m['ss_contrast']['R'])
    assert lo<(A[0]/B[1]**2).ln()<(A[1]/B[0]**2).ln()<hi
    assert D(m['ss_contrast']['width_upper'])>=(A[1]/A[0]*(B[1]/B[0])**2).ln()
    print('shell coefficients, all cells at selected cap, posterior cost and log bounds OK')
if __name__=='__main__': verify()
