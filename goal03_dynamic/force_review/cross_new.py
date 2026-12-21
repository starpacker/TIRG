"""Weighted second moments with direct common-direction and diagonal prices."""
from weighted_force import *


@cache
def intensity(K,kind,f,theta,g,l,inv):
    y=graph.intensity(K,kind,f,theta,g,l,inv)
    if y is not None or not inv:return y
    return gauss(K,kind,f,theta,g,l,inv,2)


@cache
def product_price(K,kind,f,h,g,l,i,t):
    A=f[0]+h[0]+i
    B=f[1]+h[1]+t
    nums=[]
    for R in ranks:
        if R<A+B:continue
        x=F(A+B,R)
        # Share 2*x derivative slots among the groups with displacement legs.
        n=bool(f[1])+bool(h[1])
        th=min(F(1),2*x/n) if n else F()
        left=th if f[1] else F()
        right=th if h[1] else F()
        p=intensity(K,kind,f,left,g,l,1-x)
        if p is None:continue
        q=intensity(K,kind,h,right,g,l,1-x)
        if q is None:continue
        nums.append(displacement(A,B,R,left+right)*rt(p*q))
        if not A+B:break
    return min(nums) if nums else None


def manual(K,kind):
    v,d=upstream.bins(K,kind)
    labels=sorted({(a,b,int(h>0)) for a,b,c,h in [*v,*d]})
    values=[]
    for j in range(5):
        total=F()
        for g,l,i,t,w in Uterms(j):
            def cross(f,h):return product_price(K,kind,f,h,g,l,i,t)
            diag={f:cross(f,f) for f in labels}
            assert all(v is not None for v in diag.values())
            p=sum(diag.values())
            for n,f in enumerate(labels):
                for h in labels[:n]:
                    old=rt(diag[f]*diag[h])
                    price=cross(f,h)
                    p+=2*min(old,price if price is not None else old)
            total+=w*p
        values.append(out(rt(total)))
    return values


def run():
    ref=load('force_review/kernels')
    result={}
    for kind in ['D','R','U']:
        for k in [9,18,45]:
            values=manual(k,kind)
            old=ref[str(k)][kind]['baseline']
            assert all(F(y)<=F(x) for x,y in zip(old,values))
            result.setdefault(k,{})[kind]=values
            print(k,kind,values,file=sys.stderr,flush=True)
    return result


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
