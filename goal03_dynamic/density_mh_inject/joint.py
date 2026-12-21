"""Upper-rounded powers and joint camera weights, without tangent_inject/tangent_gram imports."""
from marginal import *
from clock import gross,rows,price
def fmt(x):
    d=10**19
    b=ceil(x*d)
    return str(b//d)+'.'+str(b%d).zfill(19)
def rootp(x,p):
    y=F(p)
    return rt(x**y.numerator,y.denominator) if y else F(1)
@cache
def mixed(zid,n,k,j):
    z=rows()[zid]
    beta=min(F(1),F(2*j*(k-n),k*n))
    ell=(1-beta)*k/2
    l=int(ell)
    u=ell-l
    return rootp(z[k][l],(1-u)*2/k)*rootp(z[k][l+1],u*2/k)
def choose(w,i,n,refine=False):
    h=max(w)
    data=rows()
    vals=[rt(x[n][-1],n//2)for x in data[:i]]
    best=[h*z for z in vals]
    if n==2:
        m,v=operate([w[shell.index(a)]for a in Q])
        best=[m*x['mean']+rt(cs*v)*x['sd']for x in data[:i]]
        if not refine:return sum(best)/500
        best=[min(a,h*b)for a,b in zip(best,vals)]
    def options(ops):
        for a,d in ops:
            assert 0<=a<h
            for k in range(n+2,11,2):
                for j,m in d.items():
                    beta=min(F(1),F(2*j*(k-n),k*n))
                    q=rootp(m,beta)*rootp(h-a,1-beta)
                    for z,x in enumerate(vals):
                        best[z]=min(best[z],a*x+q*mixed(z,n,k,j))
    options(upper(w))
    if refine:options(upper(w,True))
    return sum(best)/500
axis=tuple(A[Q.index(h)]**2 for h in shell)
damp=tuple(1-F(1,1000)*(k+F('1.858'))for k in shell)
assert all(0<v<1 for v in damp)
def run():
    original,strong=start()
    raw=gross(original,False)
    better=gross(strong,True)
    C={2:F('.004071410'),4:F('.015651'),6:F('.027955')}
    assert all(raw[j]<=C[j]for j in C)
    limits=list(map(F,('.000532472','.001885874','.01298645')))
    r=F(1,16)
    rho=F(24)
    joint=tuple(1-r+rho*x for x in axis)
    def weight(w,i):
        return tuple(z*(1-a**(2*i))/(1-a*a)for z,a in zip(w,damp))
    grid={}
    for w,name in (((F(1),)*8,'flat'),(axis,'axis'),(joint,'joint')):
        grid[name]={}
        for n in (2,4,6):
            simple=[choose(weight(w,i),i,n)for i in range(1,16)]
            refined=[choose(weight(w,i),i,n,True)for i in range(1,16)]
            assert all(a>=b for a,b in zip(simple,refined))
            grid[name][n]=(sum(simple),sum(refined))
        print(name,[[float(a)for a in z]for z in grid[name].values()],flush=True)
    source=dict(flat=F('.000209423'),axis=F('.0000034031'))
    assert all(grid[k][2][0]<x for k,x in source.items())
    old={};new={}
    for n,k,x in zip((2,4,6),'UVW',limits):
        s,t=[(1-r)*grid['flat'][n][a]+rho*grid['axis'][n][a]for a in (0,1)]
        y,z=grid['joint'][n]
        if n==2:old[k]=r*C[2]+(1-r)*source['flat']+rho*source['axis']
        else:old[k]=r*raw[n]+min(s,y)
        new[k]=r*better[n]+min(t,z)
        assert new[k]<old[k]<x
    return dict(full={str(n):list(map(fmt,(original[n],strong[n],raw[n],better[n]))) for n in (2,4,6)},
                nonzero={k:{str(n):list(map(fmt,y))for n,y in v.items()}for k,v in grid.items()},
                baseline={k:fmt(v)for k,v in old.items()},tight={k:fmt(v)for k,v in new.items()})
if __name__=='__main__':
    assert __debug__
    v=run()
    print(json.dumps(v,indent=1))
    f=here/'checked.json'
    if '--store'in sys.argv:
        with f.open('x')as fp:json.dump(v,fp,indent=1);fp.write('\n')
    else:assert v==json.loads(f.read_bytes())
