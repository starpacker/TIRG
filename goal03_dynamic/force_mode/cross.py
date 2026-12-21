"""Cross prices in a common displacement direction."""
from group import *
@lru_cache(None)
def sources(A,B):
    m=A+B
    vals=[]
    if m==0:return [(F(1),F(),F(1))]
    for r in range(2,15,2):
        if r<m:continue
        vals.append((1-F(m,r),F(m,r),r))
    return vals
@lru_cache(None)
def angular(A,B,t1,t2,r):
    if not A+B:return F(1)
    x=F(A+B,r)
    h=min(F(B),2*x)
    assert h>=t1+t2
    c=up(energy[r],h/2)*up(radius[r],x-h/2)*up(F(1,9),(h-t1-t2)/2)
    if A+B>h:c*=up(F(A,A+B-h),F(A,2))*up(F(B-h,A+B-h),(B-h)/2)
    return c
@lru_cache(None)
def cross(K,kind,f,g,xi,V,i,j):
    A=f[0]+g[0]+i
    B=f[1]+g[1]+j
    opts=[]
    for inv,x,r in sources(A,B):
        theta1=x if f[1] else F()
        theta2=x if g[1] else F()
        if f[1] and not g[1]:theta1=min(F(1),2*x)
        if g[1] and not f[1]:theta2=min(F(1),2*x)
        t1=intensity(K,kind,f,theta1,xi,V,inv)
        if t1 is None:continue
        t2=intensity(K,kind,g,theta2,xi,V,inv)
        if t2 is None:continue
        opts.append(angular(A,B,theta1,theta2,r)*rt(t1*t2))
    if not opts:return None
    return min(opts)
def total(K,kind,j,keys):
    details={}
    for a,f in enumerate(keys):
        for g in keys[a:]:
            z=0
            for t in range(j+1):
                for i in range(2*t+1):
                    for l in range(2*(j-t)+1):
                        args=(2*t-i,2*(j-t)-l,i,l)
                        v=cross(K,kind,f,g,*args)
                        old=rt(pr(K,kind,f,*args)*pr(K,kind,g,*args))
                        if v is None:v=old
                        z+=comb(j,t)*delta**(j-t)*comb(2*t,i)*comb(2*(j-t),l)*min(v,old)
            details[str((f,g))]=out(z*(1 if f==g else 2))
    return out(rt(sum(map(F,details.values())))),details
def run(K,kind):
    v,d=bins(K,kind)
    keys=sorted({(a,b,int(h>0)) for a,b,c,h in [*v,*d]})
    return [total(K,kind,j,keys)[0] for j in range(4)]
if __name__=='__main__':print(json.dumps({k:{kind:run(k,kind) for kind in ['R','U']} for k in indices},indent=2))
