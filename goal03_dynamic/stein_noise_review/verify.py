"""Independent Wick audit via ordinary polynomials and the Fourier heat operator."""
import os,sys,json
from pathlib import Path
from collections import Counter
from functools import cache
from fractions import Fraction as F
from math import isqrt, factorial, prod, ceil
from itertools import combinations,product
for t in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[t]='1'
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein_cv'))
from verify import S,o,m,b,H,L,e1,K,q,ell,C,R,neg,add,d0,pairs,prices
sys.path.pop(0)
assert __debug__
scale=10**9
index={t:i for i,t in enumerate(S)}
z=index[o]
n=len(S)
inv=[index[neg(t)] for t in S]
k=[K(t) for t in S]
assert n==123
rate=[q(t) for t in S]
shells=sorted(set(k))
P={t:[(index[i],index[j]) for i,j in row] for t,row in pairs.items()}


@cache
def trunc(x,den=1):
    # The true whitened coefficient is x/sqrt(den).
    w=x*x*scale**2/den
    r=isqrt(w.numerator//w.denominator)
    assert r*r<=w<(r+1)**2
    return r if x>=0 else -r


@cache
def lin(left,right,t):
    u=F()
    for a,b0 in [(left,right),(right,left)]:
        u+=(m+a)/((m+a)**2+(m+t)**2)*(b/2-H[b0]/(m+b0)-d0(a,t,b0))
    return u


@cache
def raw(a,b0,i,j,t):
    # Unsymmetrized Gram B^* diag(ell) B. The two inputs add rather than subtract.
    if not t:return F()
    return (m/6+F(t,8))*4*(m+b0)*(m+a)/(((m+b0)**2+(m+i)**2)*((m+a)**2+(m+j)**2))


@cache
def quad(a,b0,i,j,t,u,diagonal):
    y=(raw(a,b0,i,j,t)+raw(a,b0,j,i,u))/2
    if diagonal:
        assert i==j and a==b0
        y+=m/3/((m+a)**2+(m+i)**2)
    return trunc(y,(m+i)*(m+j))


def plain():
    # For each output momentum difference use unlabelled monomials including
    # the ordinary constant term (both the diagonal and the normal ordering shift).
    group=[[K(add(a,b0)) for b0 in S] for a in S]
    out=Counter()
    count=[0,0,0]
    limit=0
    for t,bucket in P.items():
        a0=len(bucket)
        legs=[(i,j) for i,j in bucket if i<=j]
        linear=t in index
        diag=t==o
        table=[]
        for a,h in bucket:
            # a-b=t for the Hermitian row (a,b).
            j0=inv[h]
            y0=trunc(-e1/rate[a]) if diag else 0
            y1=trunc(lin(k[a],k[j0],K(t)),q(t)) if linear else 0
            count[0]+=int(diag)
            count[1]+=int(linear)
            row=[]
            for i,j in legs:
                value=quad(k[a],k[j0],k[i],k[j],group[j0][i],group[j0][j],diag)
                mult=1 if i==j else 2
                row.append(mult*value)
                count[2]+=mult
                if diag:y0-=mult*value
            table.append([y0,y1]+row)
        labels=[(),(index[t],) if linear else ()]+legs
        A=np.array(table,dtype=np.int64)
        limit=max(limit,int(abs(A).max())**2*a0)
        assert limit<2**63
        B=(A.T@A).tolist()
        dual=[tuple(inv[i] for i in lab) for lab in labels]
        for row,i in zip(B,labels):
            for val,j in zip(row,dual):
                if val:out[tuple(sorted(i+j))]+=val
    out={key:value for key,value in out.items() if value}
    assert all(not any(sum(S[j][d] for j in key) for d in range(3)) for key in out)
    return out,count,limit


def heat(poly,sign=1):
    # e^(sign*Delta/2), with complex Fourier Delta = sum_i d_i d_{-i}.
    ans=Counter(poly)
    for degree in [1,2]:
        nx=Counter()
        for args,x in poly.items():
            for i,j in combinations(range(len(args)),2):
                if inv[args[i]]==args[j]:
                    nx[args[:i]+args[i+1:j]+args[j+1:]]+=x
        for args,x in nx.items():
            assert x%degree==0
            nx[args]=sign*x//degree
        ans.update(nx)
        poly=nx
    return {key:value for key,value in ans.items() if value}


def reproduce_main(check):
    # The primary program has no coefficient export. Capture only its completed
    # Wick dictionaries at function return, without changing the program.
    sys.path.insert(0,str(here.parent/'stein'))
    import noise
    sys.path.pop(0)
    data=[]
    def collect(frame,event,arg):
        if event=='return' and frame.f_code is noise.wick.__code__:
            data.extend(frame.f_locals['coeff'])
    saved=sys.getprofile()
    try:
        sys.setprofile(collect)
        size,sqs=noise.wick()
    finally:
        sys.setprofile(saved)
    assert len(data)==5
    assembled={}
    for d,row in enumerate(data):
        for lab,coeff in row.items():
            assert len(lab)==d
            if coeff:assembled[lab]=coeff
    assert assembled==check
    return size,sqs


def norms(wick):
    ans=[0]*5
    for key,value in wick.items():
        count=prod(factorial(t) for t in Counter(key).values())
        assert wick[tuple(sorted(inv[j] for j in key))]==value
        ans[len(key)]+=value**2*count
    return [F(y,scale**4*factorial(d)) for d,y in enumerate(ans)]


def root(x,p):
    den=10**22
    val=x*den**p
    a,b1=0,1
    while b1**p<val:b1*=2
    while b1-a>1:
        i=(a+b1)//2
        if i**p<val:a=i
        else:b1=i
    assert a**p<val<=b1**p
    return F(b1,den)


def gaussian(coef,steps):
    # Independent ordinary polynomial powers, not the chaos recurrence.
    unit=10**31
    c=list(coef)+[F()]*(5-len(coef))
    a=[c[0]-c[2]+3*c[4],c[1]-3*c[3],c[2]-6*c[4],c[3],c[4]]
    assert all((x*unit).denominator==1 for x in a)
    a=[int(x*unit) for x in a]
    moment=[1]
    for j in range(2*steps):moment.append((2*j+1)*moment[-1])
    out=[F(1)]
    power=[1]
    for j in range(1,steps+1):
        b0=[0]*(len(power)+4)
        for i,u in enumerate(power):
            for l,v in enumerate(a):
                b0[i+l]+=u*v
        power=b0
        out.append(F(sum(x*y for x,y in zip(power[::2],moment)),unit**j))
    return out


def expected(size,sqs,report):
    assert min(prices(t)[5] for t in S if tuple(sorted(t))==t and min(t)>=0)>F('.539')**2
    c=[root(x,2) for x in sqs]
    left=gaussian(c,14)
    right=gaussian([root(F(x),2)/scale for x in size],28)
    def printed(x):
        return F(ceil(x*10**16),10**16)
    assert [printed(x) for x in c]==list(map(F,report['coefficients']))
    for j in range(2,29,2):
        err=root(right[j],j)
        full=root(left[j//2],j)+err
        for key,v in zip(('error','M','N'),(err,full,full/F('1.539'))):
            assert printed(v)==F(report['bounds'][str(j)][key])


def direct_setup():
    # Rows of B correspond to all retained and unretained pair momenta.
    # Mark zero row by a zero weight, and do not cut at the physical bandwidth.
    pairkeys=list(pairs)
    row={t:i for i,t in enumerate(pairkeys)}
    xA,xB,xT,cc,rr,ll,zz,aa=[],[],[],[],[],[],[],[]
    for i,u in enumerate(S):
        for j,v in enumerate(S):
            t=add(u,v)
            xA.append(i);xB.append(j);xT.append(row[t])
            cc.append(float(C(u,v)))
            rr.append(float(R(u,v)*ell(o)))
            ll.append(float(ell(t)) if t!=o else 0.)
            zz.append(index.get(t,z))
            if t in index:
                aa.append(float(C(u,v)*(b/2-H[K(t)]/q(t)-d0(K(u),K(v),K(t)))))
            else:
                aa.append(0.)
    i,j,t,c,r,l,zz,a=map(np.asarray,(xA,xB,xT,cc,rr,ll,zz,aa))
    rate_f=np.array(rate,float)
    dc=np.bincount(i,(l*c*c+r)/rate_f[j])
    d=np.array([float(ell(u)) if u!=o else 0. for u in pairkeys])
    def direct(g):
        x=g/np.sqrt(rate_f)
        gram=np.zeros((len(d),n),dtype=complex)
        gram[t,i]=c*x[j]
        v=gram.conj().T@(d[:,None]*gram)
        v+=np.diag(np.bincount(i,r*abs(x[j])**2)-dc-float(e1)/rate_f)
        w=np.zeros((n,n),complex)
        keep=a!=0
        w[zz[keep],i[keep]]=a[keep]*x[j[keep]]
        v+=(w+w.conj().T)/2
        assert np.max(abs(v-v.conj().T))<5e-14
        assert np.max(abs(v-v[::-1,::-1].conj()))<5e-14
        eig=np.linalg.eigvalsh(v)
        assert eig.min()>-.70933
        assert np.linalg.norm(np.sqrt(1+eig)-1)*1.539<=np.linalg.norm(eig)
        return np.linalg.norm(v)
    return direct


def evaluate(raw,wick,count):
    direct=direct_setup()
    fields=[]
    # Deterministic Fourier probes with integer real and imaginary parts.
    for a in range(5):
        g=np.zeros(n,complex)
        if a==1:g[z]=-3
        if a==2:
            g[z]=1
            for h,x in [((0,1,0),1-2j),((2,1,2),-1+1j),((0,-2,1),-1)]:
                g[index[h]]=x
                g[index[neg(h)]]=x.conjugate()
        if a>=3:
            for i in range(61):
                g[i]=(i*(i+1)*a%5-2)+1j*((i+1)*(a+2)%7-3)
                g[inv[i]]=g[i].conjugate()
            g[z]=a-3
        fields.append(g)
    @cache
    def normal(key):
        # Isserlis recursion with one distinguished input.
        if not key:return np.ones(len(fields),np.complex128)
        x=arr[:,key[0]]*normal(key[1:])
        for j in range(1,len(key)):
            if key[j]==inv[key[0]]:x-=normal(key[1:j]+key[j+1:])
        return x
    arr=np.array(fields)
    def reconstruct(source,ordered):
        v=np.zeros(len(fields),np.complex128)
        for key,c in source.items():
            v+=(c/scale**2)*(normal(key) if ordered else np.prod(arr[:,key],axis=1))
        assert np.max(np.abs(v.imag))<1e-10
        return np.sqrt(v.real)
    plain_eval=reconstruct(raw,False)
    wick_eval=reconstruct(wick,True)
    assert np.max(abs(plain_eval-wick_eval))<1e-10
    summary=[]
    for i,g in enumerate(fields):
        base=direct(g)
        u=np.linalg.norm(g)**2
        threshold=(np.sqrt(count[0])+np.sqrt(count[1]*u)
                   +np.sqrt(count[2]*(u*u-2*u+n)))/scale
        err=abs(wick_eval[i]-base)
        assert err<=threshold+1e-10,(i,err,threshold,wick_eval[i],base)
        summary.append(dict(gram_norm=round(float(base),12),
                            wick_norm=round(float(wick_eval[i]),12),
                            absolute_difference=round(float(err),12),
                            rounding_allowance=round(float(threshold),12)))
    return summary


def run():
    raw,count,max_product=plain()
    wick=heat(raw)
    assert heat(wick,-1)==raw
    sqs=norms(wick)
    main_counts,main_sqs=reproduce_main(wick)
    data=json.loads((here.parent/'stein/noise.json').read_bytes())
    assert count==main_counts==data['size']
    assert sqs==main_sqs==list(map(F,data['squared']))
    expected(count,sqs,data)
    stats=lambda x:[sum(len(key)==d for key in x) for d in range(5)]
    return dict(nonzero_plain=stats(raw),nonzero_wick=stats(wick),
                maximum_integer_gram_bound=max_product,ordered_slots=count,
                matching_wick_labels=len(wick),matching_bounds=42,
                wick_squared=list(map(str,sqs)),probes=evaluate(raw,wick,count))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
