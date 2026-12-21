"""Verify the polynomial matrix in radius and polar coordinate, without the floating search."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
from math import comb,lcm
here=Path(__file__).resolve().parent
get=lambda name:json.loads((here.parent/(name+'.json')).read_bytes())
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.tail_cv.verify import P,y as r,v as t,certify
from math import ceil
def up(x):
    n=ceil(x*10**18)
    return str(n//10**18)+'.'+str(n%10**18).zfill(18)
d=F('.115')
U=r*r
Y=r*t
V=U*(1-t*t)/d
Z=Y+F('.824')
h=Y**2+d*d*V
def drift(k):
    return (1+122*d-Y*Z-Y*Z**3/6+(-d-Z*(Y+d*Z)/2)*V+(-d+F('.02')*Y)*k*V-d*V*V/6
            +V*(Y+3*d*Z-F('.06')*d*k)**2/(24*d))
def mat(poly):
    # r >= 0, t=(b-1)/(b+1) in [-1,1].
    L=lcm(*(x.denominator for x in poly.values()))
    lo=min(i for i,j in poly)
    nx,ny=map(max,zip(*poly))
    assert ny<=4
    a=[[0]*(ny+1) for j in range(nx-lo+1)]
    for (i,j),x in poly.items():
        for k in range(j+1):
            for u in range(ny-j+1):
                a[i-lo][k+u]+=int(L*x)*(-1)**(j-k)*comb(j,k)*comb(ny-j,u)*3**(i-lo)
    return a
def check(K,p,vec,adj,callback=None):
    q=K+F('2.974')
    i=str(K)
    a='adc'[(9,18,45).index(K)]
    M=list(map(F,get('jac_cost/checked')['upper'][i][:p+1]))
    D=[F(x)**2 for x in get('strong_angular/force')[i]['rms'][:p+1]]
    E=[F(get('six_defect/weighted')['mode'][i][0]['upper'])]+[
        F(get('strong_angular/source')[f'{K}_{j}']['velocity_new']) for j in range(1,p+1)]
    old=list(map(F,get('strong_score/units')['Dminus2'][a]))
    n=p+1
    vals=[F(x,10**12) for x in vec]
    assert len(vals) in (5*n-1,6*n-1) and min(vals)>=0 and 0<=adj<1
    # Add a multiple of the target also to the right. The correction is moved to the left.
    def poly(coef):return sum((v*U**j for j,v in enumerate(coef)),P(0))
    b=(1-adj)*U**p
    z,c,B,e=[poly(vals[j:j+n]) for j in range(0,4*n,n)]
    h0=poly(vals[4*n:5*n-1])
    W=poly(vals[5*n-1:])
    A=c+e+h0-b
    P0=z-b+e/2+h0
    assert all(x>=0 for x in A.values()) and A and B
    g=poly([j*vals[j] for j in range(1,n)])
    f=poly([j*(j-1)*vals[j] for j in range(2,n)])
    R=P0-e/4
    stats=[]
    prices=[u/q for u in M]+D+M+E+old[:p]
    if len(vals)==6*n-1:prices.extend(map(F,get("shifted_audit/row")[i]["zero"][:n]))
    for k in [9,81]:
        Z0=R-(g*drift(k)+2*h*f)/q
        poly1=A*B*Z0-B*P0**2-4*A*h*(g/q)**2
        if W:poly1=poly1*(B+W)+4*A*W*Y**2*(g/q)**2
        if callback:callback(k,mat(poly1))
        else:stats.append(certify(mat(poly1)))
    if callback:return
    total=sum(x*y for x,y in zip(vals,prices,strict=True))
    return dict(bound=up(total/(1-adj)),previous=up(old[p]),adjustment=str(adj),
                leaves=sum(x for x,y in stats),depth=max(y for x,y in stats))
def run(name="refined"):
    data={}
    for key,vec in get('shifted/'+name).items():
        K,p=map(int,key.split('_'))
        for j in (0,1,2,4,8,16,32,64,128,256,512,1024,2048,4096):
            try:
                data[key]=check(K,p,vec,F(j,10000))
                break
            except AssertionError:pass
        if key not in data:raise ArithmeticError(key)
    return data
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run('split' if '--split' in sys.argv else 'refined'),indent=1))
