"""A certified Gaussian graph bound for the matrix square root perturbation."""
from form import *
from math import isqrt,comb,factorial
from pathlib import Path
import numpy as np

scale=10**9
@cache
def fixed(x,variance):
    # round the whitened kernel towards zero
    y=x*x*scale**2/variance
    n=isqrt(y.numerator//y.denominator)
    assert n<=10**8
    return n if x>=0 else -n


@cache
def linear(a,b,d):
    return fixed((ell(b,d,a)+ell(a,d,b))/2,q(d))


@cache
def quadratic(a,b,i,j,t,u,diag):
    v=(L(t)*c(b,i)*c(a,j) if t else 0)+(L(u)*c(b,j)*c(a,i) if u else 0)
    if diag:v+=2*L(0)*r(a,i)
    return fixed(F(v,2),q(i)*q(j))


def wick():
    # Standardized Fourier legs satisfy E[G_i G_j]=1_{i+j=0}.
    n=len(S)
    index={a:i for i,a in enumerate(S)}
    sq=[K(i) for i in S]
    hits=defaultdict(list)
    vectors=[[0]*n for _ in S]
    for a,x in enumerate(S):
        for b,y in enumerate(S):
            t=sub(x,y)
            hits[t].append((a,b))
            vectors[a][b]=K(add(x,y))
    coeff=[Counter() for _ in range(5)]
    size=[0,0,0]
    for t,group in hits.items():
        k=K(t)
        lin=k in ns
        g=len(group)
        mat=[]
        for a,b in group:
            row=[fixed(-e1/q(sq[a]),F(1)) if not k else 0,
                 linear(sq[a],sq[b],k) if lin else 0]
            row.extend(quadratic(sq[a],sq[b],sq[i],sq[j],vectors[b][i],
                                 vectors[b][n-1-j],not k) for i,j in group)
            mat.append(row)
        X=np.array(mat,dtype=np.int64)
        assert g<=123 and g*10**16<2**63
        G=(X.T@X).tolist()
        size[0]+=g*int(not k)
        size[1]+=g*int(lin)
        size[2]+=g*g
        coeff[0][()]+=G[0][0]+G[1][1]
        if not k:coeff[1][(61,)]+=2*G[0][1]
        if lin:
            h=index[t]
            coeff[2][tuple(sorted((h,122-h)))]+=G[1][1]
        for o,(i,j) in enumerate(group,2):
            v=G[o]
            coeff[0][()]+=2*v[o]
            coeff[2][tuple(sorted((i,122-i)))]+=4*v[o]+2*v[0]
            if lin:
                coeff[3][tuple(sorted((122-h,i,122-j)))]+=2*v[1]
                if i==h:coeff[1][(61,)]+=4*v[1]
            for l,(a,b) in enumerate(group,2):
                coeff[4][tuple(sorted((i,122-j,122-a,b)))]+=v[l]
    assert size[:2]==[123,7009]
    sqs=[]
    for d,H in enumerate(coeff):
        # Each sorted label carries the total over d!/prod(m_i!) ordered tuples.
        raw=sum(val*val*mult(key) for key,val in H.items())
        sqs.append(F(raw,factorial(d)*scale**4))
    return size,sqs


def mult(key):
    m=1
    for r in range(1,len(key)):
        if key[r]==key[r-1]:
            j=r-1
            while j>0 and key[j-1]==key[r]:j-=1
            m*=r-j+1
    return m


def upper(x,p=2):
    if not x:return F()
    s=10**22
    a=ceil(x*s**p)
    if p==2:return F(1+isqrt(a-1),s)
    x0=0
    x1=1<<((a.bit_length()+p-1)//p)
    while x1>x0+1:
        mid=(x0+x1)//2
        if mid**p>=a:x1=mid
        else:x0=mid
    assert x1**p>=a
    return F(x1,s)


def hermite(coeff,n):
    z={0:1}
    values=[1]
    for _ in range(n):
        a=Counter()
        for k,x in z.items():
            for j,y in enumerate(coeff):
                for l in range(min(k,j)+1):
                    a[k+j-2*l]+=x*y*comb(k,l)*comb(j,l)*factorial(l)
        z=a
        values.append(z.get(0,0))
    return values


def run():
    size,sqs=wick()
    a=[upper(x) for x in sqs]
    raw=hermite(a,14)
    e=hermite([upper(s)/scale for s in size],28)
    factor=F(1,1+F('.539'))
    table=json.loads(Path(__file__).with_name('form.json').read_bytes())
    assert F('.539')**2<F('.29067')<1-F(table['covariance_loss_upper'])
    res={}
    for s in range(1,15):
        n=2*s
        error=upper(e[n],n)
        norm=upper(raw[s],n)+error
        res[n]=dict(error=out(error),M=out(norm),N=out(factor*norm))
    return dict(size=size,scale=scale,coefficients=list(map(out,a)),squared=list(map(str,sqs)),bounds=res)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
