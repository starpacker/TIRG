"""Upper-rounded three-root L2,L4,product prices with/without axis sectors."""
from upper import *
from functools import cache
def power(x,a):
    assert x>=0 and a>=0
    if x==0 and a>0:return F()
    q=x**a.numerator*10**(24*a.denominator)
    k=a.denominator
    if k==1:return F(ceil(q),10**24)
    lo=0;hi=1<<((q.numerator.bit_length()+k-1)//k)
    while hi-lo>1:
        t=(lo+hi)//2
        if t**k>=q:hi=t
        else:lo=t
    return F(hi,10**24)
@cache
def coef(axis):
    if axis:
        w=load('density_lag_onebern/contractions'+('2' if axis==2 else ''))['overlap']
    vals=[]
    for j in range(1,10):
        for k in range(1,j+1):
            for t in range(k+1):
                a=F(w[f'{j},{k},{t}'][0]) if axis else F(2,3)
                vals.append((j,k,j+k-2*t,(1+(j!=k))*coeff(j,k,t)*rt(a)))
    return vals
def capsule(v,r,axes):
    # 1/p=1/2-1/r
    alpha=F(4,r)
    plain=rt(sum(F(r+2,r-2)**j*y*y for j,y in enumerate(v)))
    head=rt(sum(power(F(3),j*alpha)*y*y for j,y in enumerate(v)))
    u=[power(F(1,3),j*(1-alpha)/2)*y for j,y in enumerate(v)]
    for axis in axes:
        out=[F()]*19
        for j,k,n,c in coef(axis):out[n]+=c*u[j]*u[k]
        val=power(head,1-alpha)*power(sum(s*s for s in out),alpha/4)
        plain=min(plain,val)
    return plain
def calculate(use_axis):
    bounds=load('density_ou_guard/bounds')
    g=load('density_multiplier_t/inputs')['moments']
    result=[]
    for label,tag in zip('acd',[(0,0,1),(0,1,2),(0,1,1)]):
        axes=set(tag)if use_axis else {0}
        norm=g[str(tag)]
        v=list(map(F,bounds[label]['guarded']))
        assert not v[0]
        px={r:capsule(v,r,axes)for r in range(4,25,2)}
        z=min(t*F(norm[str(r)])for r,t in px.items())
        result.append([rt(sum(y*y for y in v)),px[4],z,F(norm['2'])])
    q=sum(t*t*(k+F('2.974'))**2/(4*k*m)for (t,*_),k,m in zip(result,(9,45,18),(6,24,12)))
    return dict(matrix=[list(map(up,row))for row in result],q=up(q))
if __name__=='__main__':
    x={'axis':calculate(True),'circular':calculate(False)}
    print(json.dumps(x,indent=1))
    path=root/'matrix.json'
    if '--write'in sys.argv:
        with path.open('x')as f:json.dump(x,f,indent=1);f.write('\n')
    assert x==json.loads(path.read_bytes())
