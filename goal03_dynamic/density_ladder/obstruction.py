"""A feasible point in a block-norm relaxation. No claim on true signed expectations."""
from pilot import groups,O
from fractions import Fraction as F
from pathlib import Path
from math import factorial as f,comb,prod,isqrt,ceil
from collections import Counter
import sys,json
assert __debug__
here=Path(__file__).resolve().parent
m=F('2.974')
beta=F('.824')
def read(n):return json.loads((here.parent/(n+'.json')).read_bytes())
def floor(x):
    n=x*10**15//1
    return ('-'if n<0 else '')+str(abs(n)//10**15)+'.'+str(abs(n)%10**15).zfill(15)
def above(x):
    return floor(F(ceil(x*10**15),10**15))
def below(x):
    assert x>=0
    return F(isqrt(x.numerator*10**40//x.denominator),10**20)
def stats(n,z):
    d=n+z
    a=h=s=F()
    assert d in (3,4)
    for P,w in groups(n,O).items():
        W=P+(0,)*z
        Q=[m+i for i in W]
        E=sum(Q)
        y=-F(1,24)
        if d==3:
            y=sum(q*(F(sum(W)-2*i,100)-beta/2)for q,i in zip(Q,W))/3/E
        x=f(d)*comb(d,z)*w*y*y/prod(Q)
        a+=x;h+=E*x;s+=sum(4*i/q for i,q in zip(W,Q))*x
    return a,h,s
def bounds():
    units=read('density_top/prices')
    costs={}
    for row in units:
        d=row['degree'];assert d in (7,8)
        for key,v in row['by_zero'].items():
            z=int(key)
            # Convert every outward RMS endpoint to a lower interval using
            # the maximum term width and the total squared-norm rounding.
            r=F(v['rms'])
            n=v['nonzero'];L=F(row['max_width_units']*10**6,row['scale'])
            assert not v['uncertain'] and (d,z)not in costs
            sq=(r-F('1e-22'))**2-F(n,10**44)
            costs[d-z,z]=below(sq)-n*f(d)*L
    return costs
def run():
    stats0={}
    sig=energy=weighted=F()
    for i in [(3,0),(2,1),(4,0),(3,1),(2,2)]:
        a,h,s=stats(*i)
        sig+=a;energy+=h;weighted+=s
        stats0[i]=a
    # Select a single lower bound per row even if there are many options.
    targets={}
    support=F()
    lowerenergy=energy
    for b,T in bounds().items():
        choices=[(x*y/(1+(i==j)),i,j)for i,x in stats0.items()for j,y in stats0.items()
                 if i<=j and b==tuple(k+l for k,l in zip(i,j))]
        p,i,j=max(choices)
        sig+=p
        energy+=p*(b[0]*(m+81)+b[1]*m)
        weighted+=4*p*b[0]
        price=T*below(p)
        support+=price
        targets[str(b)]=dict(pair=[list(i),list(j)],amplitude_lower=floor(below(p)),cost_lower=floor(T),support_lower=floor(price))
    assert sig<F('.02')+lowerenergy/144
    assert energy<155 and weighted<F('11.072')
    assert support>14
    return dict(scope='norm-only relaxation of sectors (non-uniform,uniform)',
               vacuum={str(k):floor(below(z))for k,z in stats0.items()},terms=targets,
               sigma2_upper=above(sig),energy_range=[floor(lowerenergy),above(energy)],
               weighted_upper=above(weighted),objective_lower=floor(support))
def record(name,data):
    print(json.dumps(data,indent=1))
    path=here/(name+'.json')
    if '--write' in sys.argv:
        with path.open('x',encoding='ascii')as fp:
            json.dump(data,fp,indent=1);fp.write('\n')
    elif path.exists():assert json.loads(path.read_bytes())==data
if __name__=='__main__':record('obstruction',run())
