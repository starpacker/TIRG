"""Scalar diagonal and off-diagonal remainder of the zero-mode square-root column."""
from joint import *
from gram import form_gram
from noise import q,quad,ell,e1,K,S
from math import comb
def trunc(x,d=10**40):return F(ceil(x*d),d)
def coefficients():
    bins=[quad(0,K(i),K(i))/q(K(i)) for i in S]
    b=bins[61]
    D=-e1/q(0)
    u=ell(0,0,0)
    a=F(8033148,10**8)
    assert 0<u and a*a<=u*u/q(0)<(a+F(1,10**8))**2
    low=1+D-sum(bins)-u*u/q(0)/(4*b)
    rho=F('.90')
    assert min(bins)>0 and low>rho**2
    return a,b,D,bins[:61]+bins[62:],rho
def scalar():
    a,b,D,bins,rho=coefficients()
    # The rounded slope differs by at most 1e-8 and both 1+diagonal >= .9^2.
    sigma={p:0 for p in range(2,15,2)}
    # Standard-normal density <= .399 exp(-t^2/2)
    assert F('.399')**2*2*F('3.14159')>1
    for i in range(1000):
        l=F(i,100)
        h=l+F(1,100)
        u=F('.399')*expm(l*l/2)*(h-l)
        for sign in (-1,1):
            def f(t):return D+sign*a*t+b*(t*t-1)
            x,y=f(l),f(h)
            vmax=max(x,y)
            vmin=min(x,y)
            if l<=-sign*a/(2*b)<=h:vmin=D-b-a*a/(4*b)
            assert 1+vmin>=rho**2
            # n is increasing and >= sqrt(1+m)-1. Use safeguarded lower root for vmin.
            n=max(root(1+vmax)-1,1-root(1+vmin)+F(1,10**24))
            for p in sigma:sigma[p]+=trunc(u*n**p)
    # On |G|>10 use |sqrt(1+x)-1|<=sqrt(|x|).
    bound=b+a/10+abs(D-b)/100
    high={0:F('.399')*expm(F(50))/10}
    for p in sigma:
        high[p]=F('.399')*expm(F(50))*10**(p-1)+(p-1)*high[p-2]
        sigma[p]+=2*bound**(p//2)*high[p]
    # Centered weighted chi-squared on 122 real coordinates.
    m={0:F(1),1:F()}
    for i in range(2,15):
        m[i]=trunc(sum(comb(i-1,j-1)*2**(j-1)*factorial(j-1)*sum(c**j for c in bins)*m[i-j]
                       for j in range(2,i+1)))
    gram=form_gram(True)
    coeff=[root(F(G[0][0],factorial(d)*gram['scale']**4)) for d,G in enumerate(gram['gram'])]
    res={}
    for p in sigma:
        g=root(factorial(p)/(2**(p//2)*F(factorial(p//2))),p)
        u=root(sigma[p],p)
        e=(root(m[p],p)+g/10**8)/(2*rho)
        r=root(hermite(coeff,p//2)[-1],p)+F(stats[str(p)]['error'])
        price=root((u+e)**2+r**2/(rho*(rho+F('.539'))**2))
        res[p]=dict(main=out(u),diagonal_remainder=out(e),column_offdiag=out(r),zero=out(price))
    return res
if __name__=='__main__':print(json.dumps(scalar(),indent=2))
