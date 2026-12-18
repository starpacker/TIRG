"""Abstract capped-law integration on one common record, no physical sampler."""
from math import fsum
def increment(draw,rng,n,L,base=False):
    """Return a list of estimates indexed by degree 0..n, and call count.

    draw(None) returns Y,R,H under the reference and draw(Y) gives an
    independent copy conditional on the entire same observation Y.
    The mathematical result uses exact draws, real arithmetic and independent
    continuous uniforms. This implementation is for synthetic checks only.
    For base=True the cap is L and the estimated quantity starts at zero.
    """
    assert n>=1 and L>0
    cap=L if base else 2*L
    calls=0
    def one(y,c):
        nonlocal calls
        ny,r,h=draw(y)
        calls+=1
        assert ny is not None and r>=0 and abs(h)<=1
        u=rng.random()*c
        return ny,u<r,h,u>=L
    y,hit,h,changed=one(None,cap)
    if not hit:return [0.]*(n+1),calls
    new=[h];marks=[int(changed)]
    while len(new)<n:
        _,hit,h,changed=one(y,cap)
        if hit:
            new.append(h)
            marks.append(int(changed))
    k=sum(marks)
    if not base and k==0:return [0.]*(n+1),calls
    old=new.copy()
    if 0<k<n:
        for j,flag in enumerate(marks):
            if flag:
                while True:
                    _,hit,h,_=one(y,L)
                    if hit:
                        old[j]=h
                        break
    out=[0.];p=q=1.;r=0
    for j,(a,b,m) in enumerate(zip(new,old,marks),1):
        p*=a;q*=b;r+=m
        out.append(cap*(p if base else p-((j-r)/j)*q))
    return out,calls
def weights(n,terminal=0):
    assert n>=4 and n%2==0
    c=[0.]*(n+1)
    for j in range(2,n,2):c[j]=2/(j-1)
    c[n]=terminal
    return c
def budget(c):
    """Return absolute first-moment envelope and coefficient of L E DeltaR in E Z^2."""
    b=0.;S=[]
    for j in range(len(c)-1,0,-1):
        b+=abs(c[j])*(2-1/j)
        S.append(b*b)
    return fsum(abs(x)*(2*j-1) for j,x in enumerate(c) if j),2*fsum(S)
def robust(batch,B,M,n,cap_multiple=12):
    """Median with a hard per-batch quota of reference rows.

    batch(M,quota) must count EVERY call and stop before exceeding the quota.
    It returns a batch mean or None on exhaustion. Independent batches required.
    """
    assert B>0 and B%2 and M>0 and n>0 and cap_multiple>=12
    values=[]
    for _ in range(B):
        z=batch(M,cap_multiple*M*n)
        values.append(0. if z is None else z)
    return sorted(values)[B//2]
