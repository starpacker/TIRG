"""Endpoint gradients before the explicit Cauchy time integration."""
from motion import *
from math import perm
def upper(x,n=2):
    t=10**23
    v=x*t**n
    a=0;b=t
    while b**n<v:b*=2
    while b-a>1:
        m=(a+b)//2
        if m**n<v:a=m
        else:b=m
    return F(b,t)
def graph(B):
    @cache
    def pair(i,j,l,paired,flip):
        x=B[i][i-l if paired else l];y=B[j][j-l if paired else l]
        return sum((t*y.get(-z if flip else z,0)for z,t in x.items()),F())
    out=Counter()
    for l,w0,x,g,u,v in product(range(max(B)+1),repeat=6):
        i,j,k,m=l+w0+x,l+g+u,w0+g+v,x+u+v
        if max(i,j,k,m)>max(B):continue
        num=fac(i)*fac(j)*fac(k)*fac(m)
        den=fac(l)*fac(w0)*fac(x)*fac(g)*fac(u)*fac(v)
        z=min(pair(i,j,l,1,0)*pair(k,m,v,1,0),pair(i,k,w0,0,1)*pair(j,m,u,0,1),pair(i,m,x,0,0)*pair(j,k,g,0,0))
        out[w0+x+g+u]+=F(num,den)*old.sq(z)
    return [out[j]for j in range(2*max(B)+1)]
def transfer(B,v):
    y=[F()]*(len(v)+max(B))
    for d,level in B.items():
        r=[max(b.values(),default=F())for b in level]
        for n,x in enumerate(v):
            if not x:continue
            z=sum(comb(d,a)**2*fac(a)*perm(n,d-a)*r[d-a]for a in range(d+1))
            y[n+d]+=x*old.sq(z)
            for a in range(1,min(n,d)+1):
                m=n+d-2*a
                y[m]+=x*comb(d,a)*old.sq(perm(n,a)*perm(m,d-a)*r[a])
    return [F(ceil(t*10**30),10**30) for t in y]
def charge(a,b):
    s=old.sigma
    return a+s*old.sq(b-a*a)if a*a*(1+s*s)<=b else old.sq((1+s*s)*b)
def powers(A,N):
    B=bins(words(A),True)
    l=graph(B)
    v=[old.sq(t)for t in l]
    g={2:sum(fac(i)*b[0][0]for i,b in B.items()),4:sum(l)}
    for p in range(6,2*N+1,2):
        v=transfer(B,v)
        g[p]=sum(t*t for t in v)
    return {str(j):old.fmt(upper(charge(g[j],g[j*2]),j))for j in range(2,N+1,2)}
if __name__=='__main__':
    for x in 'FG':print(x,powers(x,12))
