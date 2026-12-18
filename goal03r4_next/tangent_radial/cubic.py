"""Pure-third-chaos contraction for injection of the dynamic radial source."""
from weights import *
from mpmath import iv
iv.dps=48
R=iv.mpf
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
def moments(arm,extra=0):
    V={(1,0,0),(1,1,0),(1,2,0) if arm=='A' else (-2,-1,0)}
    V.update([tuple(-x for x in a) for a in V])
    mask=[int(i not in V) for i in S]
    assert sum(mask)==116
    index={x:i for i,x in enumerate(S)}
    L=lcm(*(5*k+8 for k in K))
    g=[5*L//(5*k+8) for k in K]
    def d(i,j):return -9*sum(a*b for a,b in zip(S[i],S[j]))
    terms=[]
    for i,j in product(range(n),repeat=2):
        k=index.get(tuple(-x-y for x,y in zip(S[i],S[j])),-1)
        if k<0:continue
        terms.append((i,j,k,d(i,j),d(i,k),d(j,k),g[i]*g[j]*g[k]))
    for t in range(16):
        coeff=[int(a*10**10)*m*(1000000-1000*q-extra)**(2*t+1) for q,a,m in zip(Q,A,mask)]
        assert all(a*10**10==int(a*10**10) for a in A)
        den=3*50*10**10*1000000**(2*t+1)
        cov=[0]*n
        for i,j,k,dij,dik,djk,p in terms:
            cov[i]+=p*(dij*coeff[k]+dik*coeff[j]+djk*coeff[i])**2
        a=L**3*den**2
        var=F(6*sum(cov),a)
        fourth=F(108*sum(cov)**2+3240*sum(z*z for z in cov),a*a)
        # replace Gaussian Q+0.6 by Gibbs sampling via envelope
        yield var,rr(fourth*F('2.74'))**R('.25')
if __name__=='__main__':
    for arm in 'AB':
        print(arm,'lag, Gaussian rms, upper Gibbs L4')
        for t,(var,b) in enumerate(moments(arm)):
            print(t,float(var)**.5,float(b.b))
