"""Independent shared-leg multiset checks of both signed kernels, ranks three to six."""
from combine import *
sys.path.insert(0,str(here_t.parent/'density_hodge_review'))
import inspect_rows as ir
from itertools import combinations_with_replacement as cw
@cache
def p0(i,T):return ow.P(i,T)
@cache
def c0(i,T):
    d=len(T)
    if d==0:return ow.bias
    if d==1:return ow.e1
    if d==2:return ow.C2(*T,i)
    assert d==3;return F(-1,6)
def g0(i,T):
    t=c0(i,T)
    if len(T)!=2:return t
    a,b=T
    # Independent formula g=2C-D.
    return 2*t-F(K[a]+K[b]-K[i],100)+F('0.412')
def terms(k,T):
    # Shared legs of both products have equal rate. For d>=3 at most one shared leg.
    assert len(T)>=3
    for l,r in ir.multisets(T):
        for a in range(2):
            m,n=len(l)+a,len(r)+a
            if m>4 or n>3 or m+n>6:continue
            for J in cw(q,a):
                L=l+J;R=r+tuple(map(neg,J))
                y=ir.total(L)
                if y not in q:continue
                assert ir.total((y,)+R)==k
                den=ir.mul(l)*ir.mul(r)*prod(q[i]for i in J)
                f=F(fac(m)*fac(n)*ir.mul(T),den)
                yield L,R,y,f

def nominal(k,T):
    m=ow.primitive(k,1)
    s=F()
    for l,r,i,f in terms(k,T):
        u,v=len(l),len(r)
        if u<=3 and i not in ow.visible:
            t=(i,)+r
            e=ow.MC(k,t,m)-p0(k,t)*ow.avg(q[k],sum(q[z]for z in t))
            b=len(t)*e/sum(q[z]for z in t if z not in ow.visible)
            s+=f*b*c0(i,l)
        if v==1 and i in m:s+=f*m[i]*p0(i,l)
    return s
@cache
def triangle(rate):
    x=rate/250
    # Exponential comparison by reciprocal Taylor sums.
    def component(x):
        r=sum(x**i/fac(i)for i in range(28))
        t=x**28/fac(28)/(1-x/29)
        b=ceil(U/r)
        assert 1/(r+t)>F(b-1,U)
        return b
    return U,component(x/2),component(x),1+ceil(U*x*x/32)
def full(k,T):
    z=[F()]*4
    exact=[F()]*3
    for l,r,i,f in terms(k,T):
        u,v=len(l),len(r)
        a=(u+v-len(T))//2
        mult=ir.mul(T)//(ir.mul(l[:-1] if a else l)*ir.mul(r[:-1] if a else r))
        mult*=fac(u)*fac(v)
        b=0;s=F()
        for x,y in ([(g0(i,l),(v+1)*p0(k,r+(i,)))]if u<=3 else [])+([(p0(i,l),(v+1)*g0(k,r+(i,)))]if v<=2 else []):
            t=int(F(round(x*co.scale)*round(y*co.scale),co.scale))
            if a:t=int(t/q[l[-1]])
            b+=mult*t
            s+=x*y*f
        rate=sum(q[j]for j in r+(i,))
        for j,weight in enumerate(triangle(rate)):
            if j<3:
                z[j]+=b*weight
                exact[j]+=s*weight
            else:z[j]+=abs(b)*weight
    return ceil((max(map(abs,z[:3]))+z[3])/U),[int(x*co.scale/U)for x in exact]

def rows0(k):
    u=(1,0,0);r=(-1,-1,0);o=H.O;b=(0,-1,1)
    return [(k,o,o),(k,r,neg(r)),(k,o,b,neg(b)),(k,r,neg(r),o,o),(k,b,neg(b),u,neg(u),o)]

def fees(d):
    a=0
    for i,j in product(range(5),range(4)):
        for c in range(min(i,j)+1):
            if i+j-2*c==d:
                a+=((i<=3)+(j<=2))*comb(d,i-c)*fac(i)*fac(j)//fac(c)*123**c
    return 12*a
def check():
    spec=spectral()
    ans={}
    with lightlib('product.c')as dll:
        zz=modes_p()
        for k in ow.camera:
            fields=stencil2(k,zz[k])
            setrow(dll,k,fields)
            vals=[]
            for t in rows0(k):
                b=bytes(fh.index[x]for x in t)
                u=(ct.c_int64*2)()
                assert not dll.inspect(fh.index[k],b,len(t),u)
                y,e=u[:]
                z=nominal(k,t)
                assert e==ir.count(t) and abs(z*co.scale-y)<=e
                vals.append([b.hex(),y,int(z*co.scale),e])
            ans[str(K[k])]=vals
            print('hidden',K[k],flush=True)
        prep(dll,spec)
        for k in ow.camera:
            populate(dll,k,zz[k])
            for t,data in zip(rows0(k),ans[str(K[k])]):
                y,v=full(k,t)
                c=(ct.c_int64*2)()
                assert not dll.check_kernel(len(t),bytes.fromhex(data[0]),c)
                assert c[1]==fees(len(t))
                assert y==c[0] and all(abs(i)<=y+c[1]for i in v)
                data.extend([y,c[1],*v])
            print('dynamic',K[k],flush=True)
    return ans
if __name__=='__main__':
    r=check()
    f=here_t/'audit.json'
    if '--store'in sys.argv:
        with f.open('x') as out:json.dump(r,out,indent=1);out.write('\n')
    else:assert json.loads(f.read_bytes())==r
