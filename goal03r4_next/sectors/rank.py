"""Purely analytic lower bounds for full hidden transfer rank. No trajectory inputs."""
from mpmath import iv
import numpy as np
from itertools import product
from math import comb
iv.dps=38
R=iv.mpf
def exp(x):return iv.exp(x)
def modes():
    v=[k for k in product(range(-3,4),repeat=3) if k>tuple(-j for j in k) and sum(j*j for j in k)<=9]
    assert len(v)==61
    return v
def prec(k):return 1+9*sum(j*j for j in k)
def counts(n=18,keep=None):
    V=modes() if keep is None else keep
    L=3*n+1
    a=np.zeros((n+1,L,L,L),np.int64)
    a[0,0,0,0]=1
    limit=2**62-1
    for m,k in enumerate(V):
        for j in range(min(m+1,n),0,-1):
            assert np.max(a[j-1])<=limit//2 and np.max(a[j])<=limit
            v=np.roll(a[j-1],k,axis=(0,1,2))
            a[j]+=v+np.roll(a[j-1],tuple(-x for x in k),axis=(0,1,2))
    for u in range(n+1):
        # nonnegative exact count in each residue by no individual overflow
        assert sum(map(int,a[u].flat))==2**u*comb(len(V),u)
    size=list(map(int,a[:,0,0,0]))
    use=[[] for _ in size]
    for k in V:
        line=[int(a[(0,)+tuple(x*y%L for y in k)]) for x in range(-n,n+1)]
        use[0].append(0)
        for m in range(1,n+1):
            use[m].append(line[len(line)//2-1]+line[len(line)//2+1])
            line=[int(a[(m,)+tuple(x*y%L for y in k)])-line[i]-line[i+2] for i,x in enumerate(range(-n+m,n-m+1))]
            assert all(x>=0 for x in line)
    for m,l in enumerate(use):
        assert sum(l)==m*size[m]
        assert all(0<=x<=size[m] for x in l)
    return size,use
def losses():
    # t=(1-h(q+delta))^2 |X_j|^2/(2h), harmonic shift.
    # Uniform radial density domination
    c=R('4.168')
    hs={q: 1/(1-c/(2*q)-1/(2*R(q)**2)) for q in set(map(prec,modes()))}
    delta=R('1.5')
    scale={q:(1-R('.001')*(q+delta))**2/R('.002')/q for q in hs}
    t0=R(1)/64
    const=-iv.log(iv.sqrt(iv.pi)/2)
    val={q:t0*(const+(1-iv.log(t0))/2+t0/8)/scale[q] for q in hs}
    a=t0
    for i in range(1,701):
        b=a*R('1.02')
        if a>2000:break
        if a<R('5.1'):
            p=s=R(1)
            for j in range(1,32):
                p*=a*(2*j+1)/(2*j*(j+1))
                s+=p
            r=iv.sqrt(iv.pi*a)/2*exp(-a)*s
        else:r=1-1/(4*a)-3/(8*a*a)
        assert 0<r<1
        t=-iv.log(r)
        for q,h in scale.items():val[q]+=(exp(-a/h)-exp(-b/h))*t
        a=b
    assert a>1990
    for q,s in scale.items():
        val[q]=(val[q]+exp(-a/s))*hs[q]
    return val
def main():
    assert __debug__
    V=modes()
    c=R('4.168')
    assert 1+2*sum(1/R(prec(k)) for k in V)<c
    # Harmonic Gaussian envelope exp[sigma^2/2] from the integrable tilt.
    z=exp(-c*c/8)
    assert z>R('.113')
    delta=R('1.5')
    variance=15*c**3/36-delta*c**2+delta**2*c+8*delta**3/9
    assert variance<R('16.7')
    active_fee=R('0.0000001')*R(5)/3*119**2
    rejection=iv.sqrt(R('.008767')/2)+active_fee
    assert 2*exp(R('7.5')*(R('3.7')**2-1))/R('3.7')**211<R('1e-65')
    kill=active_fee/R('7.5')+R('1e-65')
    print('partition, cubic mismatch, drive, rejection, kill',*[float(x.b) for x in (z,variance,active_fee,rejection,kill)])
    val=losses()
    print('per shell harmonic loss',[(q,float(val[q].b)) for q in sorted(val)])
    size,use=counts()
    for m in range(4,len(size),2):
        d=size[m]
        rho=R(max(use[m]))/d
        harmonic=exp(-sum(v*val[prec(k)] for v,k in zip(use[m],V))/d)
        fee=iv.sqrt(R('.0005')*rho*variance)+2*active_fee+kill
        print('m, dimension, occupancy, harmonic, fee',m,d,float(rho.b),float(harmonic.a),float(fee.b))
        for subtract in (0,rejection):
            eps=R('.001')
            low=harmonic-fee-subtract
            if not low>eps:continue
            rank=z*d*((low-eps)/(1+eps))**2
            print('full' if type(subtract)==int else 'moved',float(low.a),float(rank.a))
            if m==18 and type(subtract)==int:assert rank>799000000000
            if m==12 and type(subtract)!=int:assert rank>941000000
if __name__=='__main__':main()
