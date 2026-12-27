"""Exact nominal Gaussian score shell charges with actual passive denominator floors.
Calibration only: P is the frozen leading auxiliary score, not actual numerator N.
"""
import sys,json
from pathlib import Path
p=Path(__file__).resolve().parents[2]/'density_filter_movie'
if not p.exists():p=Path('/tmp/tirg-active/goal03_dynamic/density_filter_movie')
sys.path.insert(0,str(p))
import score as S
from certify_passive_camera_energy import vis,ex,F
from itertools import combinations,product
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial
import numpy as np
D=S.scale**12
def mode(k):return vis.index(k if k in vis else S.neg(k))
def degree(W):return tuple(sum(mode(k)==i for k in W)for i in range(3))
def mul(A,B):return tuple(a+b for a,b in zip(A,B))
zero=(0,0,0)
unit=[tuple(int(i==j)for i in range(3))for j in range(3)]
def transform(W,x):
    y=x
    for k in W:
        y=(S.inv(S.rates[k])@y.reshape(5,-1)).reshape(x.shape)
        y=np.moveaxis(y,0,-1)
    return y
def dot(x,y):return sum((x*y).flat)
def trace(W,x,i,j):
    assert W[i]==S.neg(W[j])
    y=np.moveaxis(x,(i,j),(-2,-1))
    return np.sum(y*S.inv(S.rates[W[i]]),axis=(-2,-1))
def madd(z,k,x):z[k]=z[k]+x if k in z else x.copy()
def charge():
    blocks=S.tensors('A'); base=defaultdict(F); Q=defaultdict(dict); exact4=F()
    for W,(x,y,m) in blocks.items():
        x=x+y
        # Time antisymmetrize, which is exact for the nominal polynomial.
        x=(x-x[(slice(None,None,-1),)*4])*F(1,2)
        x=np.vectorize(F,otypes=[object])(x) # all entries already integers/in rational F
        # score covariance coefficients x / (m scale**6).
        n=dot(x,transform(W,x))/(m*D)
        assert n>=0
        base[degree(W)]+=n;exact4+=n
        for i,j in combinations(range(4),2):
            if W[i]!=S.neg(W[j]):continue
            left=tuple(k for a,k in enumerate(W)if a not in (i,j))
            assert len(left)==2 and left[0]==S.neg(left[1])
            # mleft = 1, since nonzero opposite modes are distinct.
            z=trace(W,x,i,j)*F(1,m)
            assert (z==-z[::-1,::-1]).all()
            assert dot(z,S.inv(S.rates[left[0]]))==0
            k=mode(W[i]);rem=mode(left[0])
            # scaling Wick2 term r_rem (r_k-1) z
            madd(Q[left],mul(unit[rem],unit[k]),z)
            madd(Q[left],unit[rem],-z)
        print("quartic",W,float(n),flush=True)
    for W,v in Q.items():
        for a,z in v.items():
            for b,w in v.items():
                base[mul(a,b)]+=dot(z,transform(W,w))/D
    assert sum(base.values())==exact4 # all lower-degree contribution vanishes at r=(1,1,1)
    return base,exact4
@lru_cache(None)
def tail(shape,x):
    if x is None:return F(),F()
    a,b=ex(F(-x));p=sum(F(x**j,factorial(j))for j in range(shape))
    return a*p,b*p
@lru_cache(None)
def mass(shape,a,b):
    l,h=tail(shape,a);ll,hh=tail(shape,b)
    return max(F(),l-hh),min(F(1),h-ll)
def volume(coeff,box):
    lo=hi=F()
    for d,c in coeff.items():
        bounds=[mass(5+di,a,b) for di,(a,b)in zip(d,box)]
        L=S.prod(x for x,y in bounds);H=S.prod(y for x,y in bounds)
        if c<0:L,H=H,L
        lo+=c*L;hi+=c*H
    assert hi>=0
    return max(lo,F()),hi
def total_volume(coeff,a,b):
    # radial scaling r for all three modes, standard energy Gamma(15).
    lo=hi=F()
    for d,c in coeff.items():
        l,h=mass(15+sum(d),a,b)
        if c<0:l,h=h,l
        lo+=c*l;hi+=c*h
    assert hi>=0
    return max(lo,F()),hi
def run():
    coeff,n=charge()
    print('nominal score norm',float(n),'homogeneous masses', {str(d):float(c)for d,c in coeff.items()},flush=True)
    shell=json.loads(Path('certify_passive_camera_energy.json').read_text());box=json.loads(Path('certify_passive_camera_energy_boxes.json').read_text());edges=box['bins']
    # Each weighted charge is a strict comparison for the exact nominal polynomial.
    # Round masses *after* signed cancellation; preserve simple fractions.
    def Dceil(x):return F(-(-x.numerator*10**30//x.denominator),10**30)
    a=0;rows=[];W=F();U=F()
    for r in shell['rows']:
        b=r['energy'];l,h=total_volume(coeff,a,b);h=Dceil(h);fee=Dceil(h/F(r['ratio_lower']));W+=fee;U+=h
        rows.append(dict(shell=[a,b],mass_upper=float(h),weighted_upper=float(fee),cumulative_upper=float(W)))
        a=b
    total,Dtail=total_volume(coeff,0,None);assert total==Dtail==n
    tailshell=total_volume(coeff,a,None)[1]
    print('shell',rows,'tail',float(tailshell),flush=True)
    cube=[];Wbox=F();Ubox=F()
    # upper p_mu/p_gamma denominator is taken as the maximum valid lower floor from
    # the containing spherical shell and coordinatewise energy box.
    # All weights are exact except printed display numbers.
    for r in box['rows']:
        idx=r['idx'];b=r['upper'];reg=[(edges[i-1],edges[i])for i in idx]
        l,h=volume(coeff,reg);h=Dceil(h)
        floor=F(r['ratio_lower'])
        for s in shell['rows']:
            if s['energy']>=sum(b):floor=max(floor,F(s['ratio_lower']));break
        fee=Dceil(h/floor);Ubox+=h;Wbox+=fee
        cube.append(dict(idx=idx,mass_upper=float(h),weighted_upper=float(fee)))
    print('boxes',float(Ubox),float(Wbox),flush=True)
    assert Ubox<=n+F(512,10**30)
    # exact independent three-way gamma union complement
    tailmass=F()
    for idx in product(range(2),repeat=3):
        if not any(idx):continue
        tailmass+=volume(coeff,[(0,edges[-1])if i==0 else (edges[-1],None)for i in idx])[1]
    result=dict(scope='exact nominal OU fourth-Wick score; frozen nominal covariance and coefficients; not true numerator; central comparison calibration only',nominal_norm2=float(n),homogeneous_masses={str(d):float(c)for d,c in coeff.items()},shells=rows,shell_tail_norm2_upper=float(tailshell),box_upper=float(Wbox),box_mass_upper=float(Ubox),box_tail_norm2_upper=float(tailmass),box_rows=cube)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
if __name__=='__main__':run()
