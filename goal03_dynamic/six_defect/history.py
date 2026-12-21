"""Uniform in all four leg times up to the common six-zero-leg cut."""
from static_mom import *
from weighted import estimate,rt
beta=F('.824')
tau=F('.016')
A=F('30.41')
half=F(1,2)
indices=(9,18,45)
sized={9:6,18:12,45:24}

@lru_cache(None)
def raw(a,b):
    # mu |Y|^a ||phi||^b
    return sum(comb(a,i)*comb(b,j)*price(a-i,b-j,0,i,j,0)
               for i in range(a+1) for j in range(b+1))
@lru_cache(None)
def force2(j,k):
    # Pointwise cubic x0 + phi. All modes here are nonzero.
    # |D_i| <= (1.974+z^2/2)|phi_i| + (|z|/2+.02*81)||phi||^2 + sqrt(122)||phi||^3/6.
    terms={(0,1):(F('1.974')+beta**2/2)*rt(half),(1,1):beta*rt(half),
           (2,1):rt(half)/2,(0,2):beta/2+F('1.62'),(1,2):half,(0,3):rt(122)/6}
    ans=0
    for l in range(j+1):
        coef=comb(j,l)*delta**(j-l)
        for (i,u),a in terms.items():
            for (t,v),b in terms.items():
                ang=F(2,sized[k]) if u==v==1 else rt(F(2,sized[k])) if min(u,v)==1 else 1
                ans+=coef*a*b*ang*raw(i+t+2*l,u+v+2*(j-l))
    return ans
@lru_cache(None)
def directed(g,z,a,b,m,d,k):
    # g=|G|, z=||Zperp||, d=|Z_i|, m=|W_i|
    n=a+b+m
    opts=[]
    for r in set([*map(F,range(max(n,2),15)),F('4.8'),F(120,19)]):
        if r<n:continue
        x=F(n)/r
        inv=1-x
        if inv<=0 and g+z+d:continue
        G=norm(0,g,inv)
        if G is None:continue
        q=mass+k
        candidates=[]
        for zshare in ([F(z,z+d),half,F(1,3),F(1,5)] if z*d else [int(bool(z))]):
            vol=norm(1,z,inv*zshare)
            if vol is None:continue
            if d:
                t=inv*(1-zshare)
                l=ceil(F(d,2)/t)
                if l>60:continue
                c=F(d,2)-(l-1)*t
                vol*=up(factorial(l)/q**l,c)*up(factorial(l-1)/q**(l-1),t-c)
            candidates.append(vol)
        if not candidates:continue
        v=G*min(candidates)
        e=min(2*x,F(m))
        h=min(2*x,F(b+m))
        v*=up(F(1,k),e/2)*up(F(1,9),(h-e)/2)
        if m:
            v*=up(half,F(m,2))*up(F(2,sized[k]),min(x,F(m,2)))
        if n>h:
            v*=up(F(a,n-h),F(a,2))*up(F(n-a-h,n-h),F(n-a-h,2))
        if h:v*=up(min(joint(r,F('.1')),joint(r,F(1))),h/2)
        if 2*x>h:v*=up(joint(r,0),x-h/2)
        opts.append(v)
    assert opts
    return min(opts)

@lru_cache(None)
def leg6(j,k):
    return sum(comb(j,q)*delta**(j-q)*comb(2*q,a)*comb(2*j-2*q,b)*comb(6,m)*
               directed(2*q-a,2*j-2*q-b,a,b,m,6-m,k)
               for q in range(j+1) for a in range(2*q+1)
               for b in range(2*(j-q)+1) for m in range(7))
def semigroup(l,v):
    return sum(comb(l,j)*tau**(l-j)*v[j]*prod(A+4*r for r in range(j,l))
               for j in range(l+1))
def main():
    vel=estimate()['mode']
    legs={k:[leg6(j,k) for j in range(5)] for k in indices}
    slots=[9,45,18,18]
    data={}
    for k in indices:
        other=slots.copy()
        other.remove(k)
        rows=[]
        for l in (2,3):
            rem=6-l
            x=prod(up(semigroup(rem,legs[i]),F(1,6)) for i in other)
            w=rt(semigroup(l,[F(a['upper']) for a in vel[k]]))
            z=rt(semigroup(l,[force2(j,k) for j in range(l+1)]))
            rows.append(dict(l=l,legs=out(x),velocity=out(w),drift=out(z),
                           velocity_history_upper=out(w*x),reverse_history_upper=out((2*w+z)*x)))
        data[k]=rows
    return dict(X_leg={k:list(map(out,v)) for k,v in legs.items()},mode=data)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
