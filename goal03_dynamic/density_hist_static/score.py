"""Path-shift denominator for the linear hidden score test."""
from shadow import *
b0=F('.824')
Z0=(0,0,0)
def high(n,trace):
    return sum(comb(n,2*j)*fac(2*j)*trace**j/(fac(j)*2**j)*b0**(n-2*j)for j in range(n//2+1))
def constants():
    trace=sum(1/Q for Q in q.values())
    def v(n):return sum(comb(n,j)*F('1.974')**(n-j)*F(-1,2)**j*high(2*j,trace) for j in range(n+1))
    V=sq(v(4)+sigma*sq(v(8)-v(4)**2))
    t=sum(K[i]/q[i] for i in q)/3
    U=sq(15+sigma*sq(945-15**2))*t
    w=sq(3+sigma*sq(96))
    return V,U,w
@cache
def hess(i,j):
    y=diff(i,j)
    d=F(36,100)*sum(x*u for x,u in zip(i,j))
    n0=(b0-d)**2 if y in q else F()
    m=n0+trace
    v=4*n0/q[Z0]+var
    return sq((m+sigma*sq(v))/(4*(q[i]+q[j])))
trace=sum(1/Q for Q in q.values())
var=sum(2/Q**2 for Q in q.values())
@cache
def charge(a,b):
    # a,b nonzero. Differences of powers use circular complex modes.
    assert a!=Z0 and b!=Z0
    return sq((2+sigma*sq(20) if a==b or a==neg(b) else 1+sigma*sq(3))/(q[a]*q[b]))
def score(cam,s,b,rate=F(1)):
    J0=J1=J2=H=D=F()
    n=Counter()
    for k,row in b.items():
        for i,x in row.items():
            a=diff(k,i)
            D+=x*row[a]
            n[canon(bytes([idx[a],idx[neg(a)]]))]+=x*x*q[i]
            J0+=x*x*q[i]/q[a]
            J1+=x*x/(2*q[i]*q[a])
            J2+=K[i]*x*x/(2*q[i]*q[a])
            for j,y in row.items():H+=abs(x*y)*hess(i,j)*charge(a,diff(k,j))
    J0+=sigma*sq(sum(weight(h)*t*t for h,t in n.items()))
    V,U,w=constants()
    delta=w*(sq(J1*V)+F('.04')*sq(J2*U))**2
    J0*=F(1,2)*(rate+1/rate)
    delta/=rate
    H*=sq(1/rate)
    J=(sq(J0)+sq(delta))**2
    return [J0,delta,D,H,J+D+H]
if __name__=='__main__':
    for s in [-1,1]:
        for mode in ('all','hid'):
            b=fields('A',s,9,9,mode)
            print('A',s,mode,list(map(float,score('A',s,b))),flush=True)
