"""Deterministic conditional Gaussian normalizers for the stabilized cubic law."""
import os,sys,math,json
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_stationary_lsi'))
from cubic import H,weight,shape
from strong import K,m,O,b,J,trace,g,sub,kernel,label,rr,iv,R,F,out,add,Counter,lru_cache
iv.dps=46
data=json.loads((here.parent/'density_stationary_lsi/bins.json').read_bytes())['p']
assert shape(data)==json.loads((here.parent/'density_stationary_lsi/cubic.json').read_bytes())['curvature']
@lru_cache(None)
def p(*w):
    z=bytes(H.index[v] for v in w)
    return F(data[min(H.images(z)).hex()])
def neg(i):return sub(O,i)
A=kernel()
q={i:k+m for i,k in K.items()}
u=tuple(i for i in K if i!=O)
V=sum(1/v for v in q.values())
center=((m-1)*V-b*b)/2-(b**4+6*b*b*V+3*V**2)/24+A*b
count=Counter(label(i)for i in u)
B=7
def pz(x):
    y=x-b
    return p(O)*y+p(O,O)*(y*y-1/m)/2+p(O,O,O)*(y**3-3*y/m)/3
@lru_cache(None)
def pv(x,i):
    return p(i,neg(i))/2+(x-b)*p(O,i,neg(i))
def scalar(x):
    return m*(x-b)**2/2-x*x/2-x**4/24+A*x+pz(x)-center
def origin(x):
    return scalar(x)-sum(pv(x,i)/q[i] for i in u)
def conditional(x,beta,t,r):
    v=sum(1/z for z in r.values())
    return (scalar(x)-v*x*x/4-v*v/8+
            sum(((m-1)/2+(x-b)*J[i]+F(t,2*beta))/r[i]+pv(x,i)*(1/r[i]-1/q[i]) for i in u))
@lru_cache(None)
def clock(lam):
    assert 0<lam<1
    v=rr(lam)
    h=-iv.log(v)/(1-v)
    a=[]
    for j in range(1,4):
        k=(R(1)/j-v*h)/(1-v)
        a.append(j*(h-k))
        h=k
    assert all(z>0 for z in a)
    return a
@lru_cache(None)
def weights(t):
    r={i:q[i]+t for i in u}
    v=sum(1/z for z in r.values())
    ww=Counter()
    for i in u:
        for j in u:ww[add(i,j)]+=1/(r[i]*r[j])
    z={}
    for i in count:
        a,b1,c=F(),F(),F()
        for l in u:
            j=sub(i,l)
            if j not in r:continue
            y=g(i,l,j)+p(neg(i),l,j)
            f=2/(r[l]*r[j])
            a+=f*y*y
            b1-=f*y
            c+=f/4
        z[i]=a,b1,c,sum(ww[sub(i,l)]/r[l]for l in u)/6
    return r,v,z
def energy(x,beta,t,r,v,z,lam):
    e=R(0)
    for i,n in count.items():
        a,b1,c,d=z[i]
        t1=(m-1+2*(x-b)*J[i]+2*pv(x,i)-(x*x+v)/2+F(t,beta))**2/r[i]
        t2=a+b1*x+c*x*x
        assert t2>=0
        e+=n*sum(c0*rr(f/r[i])for c0,f in zip(clock(lam[i]),(t1,t2,d)))
    return e
def interpolate(f):
    v=[f(F(x)) for x in (0,1,-1,2,-2)]
    a,b1,c,d,e=v
    r=(b1+c)/2-a
    s=(b1-c)/2
    w=((d+e)/2-a-4*r)/12
    t=((d-e)/4-s)/3
    return [a,s-t,r-w,t,w]
def at(f,x):
    z=f[4]
    for y in f[3::-1]:z=y+x*z
    return z
def expoly(beta,t):
    r,v,z=weights(t)
    L={i:beta*weight(i)-(beta-1)*q[i] for i in u}
    lam={i:L[i]/r[i]for i in u}
    assert min(L.values())>0
    delta=sum(n*iv.log(rr(q[i]/r[i])) for i,n in count.items())/2
    T=min(F('5.75'),(min(r.values())-F('.5'))/2)
    assert 2*T*F('3.5')**2>4
    mgf=-sum(n*iv.log(rr(1-2*T/r[i]))for i,n in count.items())/2
    shift=rr(F('10.25')**2*F('3.5')**4/min(L.values()))*iv.exp(mgf-rr(T*(F('3.5')**2-F(B*B,40))))
    eps=R('.00001')
    def f(x):
        a=conditional(x,beta,t,r)
        e=energy(x,beta,t,r,v,z,lam)
        return rr(beta*a-m*(x-b)**2/2)+delta+R(beta*beta)/2*((1+eps)*e+(1+1/eps)*shift)
    co=interpolate(f)
    for x in (F(-B),F(B),F(1,3)):
        assert abs(at(co,rr(x))-f(x))<R('1e-34')
    return co,shift
def far(beta):
    c=-sum(n*iv.log(rr((beta*weight(i)-(beta-1)*q[i])/q[i])) for i,n in count.items())/2
    total=R(0)
    for sign in (-1,1):
        def value(s):
            x=sign*(s+B)
            return c+rr(beta*origin(x)-m*(x-b)**2/2)
        a=interpolate(value)
        assert all(j<0 for j in a[1:])
        total+=iv.exp(a[0])/(-a[1])
    return total
def main(beta):
    ts=(-1,0,1,2,4,8)
    opts=[expoly(beta,t) for t in ts]
    h=R(1)/125
    C=[sum(j*(j-1)*B**(j-2)*abs(f[j])for j in (2,3,4))for f,w in opts]
    margin=[iv.exp(c*h*h/8)for c in C]
    upper=R(0)
    solo=R(0)
    for j in range(-125*B,125*B+1):
        now=[iv.exp(at(f,j*h))for f,w in opts]
        if j>-125*B:
            block=[((v+u0)*h*c/2).b for v,u0,c in zip(last,now,margin)]
            solo+=block[1]
            upper+=min(block)
        last=now
    tail=far(beta)
    scale=iv.sqrt(rr(m)/(2*iv.pi))
    return dict(no_tilt=out((solo+tail)*scale),integral=out((upper+tail)*scale),
                tail=out(tail*scale,34),shift=max(out(s,36) for f,s in opts))
def report():
    # Jensen lower uses only the first moment of the stabilizing term.
    t=F('5.75')
    c=rr(F('10.25')*F('3.5')**3/2)*iv.exp(trace(t)-rr(t*F('3.5')**2))
    assert c<R('1e-12')
    first=main(1)
    second=main(2)
    return dict(law='nu3 comparison centered at gamma Psi',center=[out(center,sgn=-1),out(center)],
                mean_lower=out(1-c,sgn=-1),mean=first,second=second,
                normalized_second_upper=out(R(second['integral'])/(1-c)**2))
if __name__=='__main__':
    assert __debug__
    obj=report()
    print(json.dumps(obj,indent=2))
    path=here/'checked.json'
    if sys.argv[1:]==['--write']:
        with path.open('x',encoding='ascii')as f:json.dump(obj,f,indent=2);f.write('\n')
    else:assert obj==json.loads(path.read_bytes())
