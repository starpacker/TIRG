"""Convolve the two explicit correction terms through rank six on one interval."""
from compact import *
U=1<<20
def spectral():
    cols=[[-1]*167949 for _ in range(3)]
    for d in range(1,5):
        for t in range(9*d+1):
            n=1487*d+4500*t
            a=F(n,125000)
            for x,j in [(a/2,0),(a,1)]:
                lo,hi=expbound(x)
                y=ceil(hi*U)
                assert y-1<lo*U<=hi*U<=y<=U
                cols[j][n]=y
            cols[2][n]=ceil(a*a*U/32)
    return tuple(co.ip(col)for col in cols)

def expbound(x):
    assert F()<x<2
    low=sum((-x)**i/fac(i)for i in range(24))
    return low,low+x**24/fac(24)
def g(k,T):
    d=len(T)
    assert q.get(k)
    if d==0:return H.e0
    if d==1:return H.e1
    if d==2:
        i,j=T
        return H.g(k,i,j)-(q[i]*H.h(i,k)+q[j]*H.h(j,k))/2
    assert d==3
    return F(-1,6)
def prep(dll,v):
    t=ct.c_int;p=ct.c_void_p
    dll.set_g.argtypes=[t,p,p,p,p];dll.set_grad.argtypes=[t,t,p,t,p]
    dll.price.argtypes=[t,p,p];dll.check_kernel.argtypes=[t,p,p]
    z={tuple(sorted((i,j))):g(k,(i,j))for k in q for i,j in H.pairs(k)}
    assert not dll.set_g(len(z),record(z),*v)
def populate(dll,k,P):
    a={};b={}
    for T,x in P.items():
        d=len(T)
        for i in set(T):
            j=T.index(i)
            W=T[:j]+T[j+1:]
            assert W not in a
            a[W]=x*d
            if d<=3:b[W]=g(k,T)*d
    assert not dll.set_grad(fh.index[k],len(a),record(a),len(b),record(b))

def main():
    from types import SimpleNamespace
    v=spectral()
    with lightlib('product.c')as dll:
        prep(dll,v)
        P=modes_p()
        for k in ow.camera:
            populate(dll,k,P[k])
            f=here_t/('dual'+str(K[k])+'.json.gz')
            data=[]
            print('lag products',K[k],flush=True)
            for d in range(1,7):
                item=bank(SimpleNamespace(stream=dll.price),k,d)
                print(d,item[0],float(F(fac(d)*item[1][0][0][1],1<<104)),flush=True)
                data.append(item)
            value=evaluate(data)
            z=dict(base=value,bins=data)
            print(value,flush=True)
            if '--store'in sys.argv:
                with gzip.open(f,'xt',encoding='ascii')as out:json.dump(z,out,separators=(',',':'))
            else:
                with gzip.open(f,'rt',encoding='ascii')as t:assert z==json.load(t)
if __name__=='__main__':main()
