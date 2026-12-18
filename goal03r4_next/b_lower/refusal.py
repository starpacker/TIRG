"""Conditional passive MALA refusal. All weights are from the original Hamiltonian."""
from mpmath import iv
from itertools import product
from collections import Counter
iv.dps=48
R=iv.mpf
s=iv.sqrt
Q=Counter(1+9*sum(j*j for j in v) for v in product(range(-3,4),repeat=3) if sum(j*j for j in v)<=9)
n=sum(Q.values())
q=max(Q)
tr=sum(k*m for k,m in Q.items())
tr2=sum(k*k*m for k,m in Q.items())
assert (n,q,tr,tr2)==(123,82,6495,408471)
K=s(s(R(45)))
J=s(s(sum(R(m)/k**2 for k,m in Q.items())))
h=R('.001')
sigma=s(2*h)
def chernoff(a,t,U):
    L=R(t)/10**6
    # probability of violating lower bound on U, under passive pi using K+2.8.
    out=L*R(U)*10**6
    for k,m in Q.items():
        b=R(2*a*(k-1))-R(a)**2*(1-1/R(k))**2
        scale=1+2*L*b
        if not scale>0:return R(1)
        out-=R(m)/2*iv.log(scale)
    return (iv.exp(out)/R('.113')).b
def gate(y,gamma,U):
    y,g,D=R(y),R(gamma),R(U)
    v=h*(s(q*g)+K*y**3/6)
    u=y+K*v
    a=q+s(45)*u**2/2
    assert h*a<1
    e=K*J*v
    sh=e/s(R(8))
    lam=1+sh**2/2+sh*s(1+sh**2/4)
    d=(2-h*a)/4-e/s(R(288))-e**2/24
    T=tr2+tr*y**2+n*u**4/4
    mu=h**2*T/2
    c=h*a*lam/2
    vr=h**4*T*a*a/2
    assert 4*d*mu>c and d>0
    m=mu-d*D
    core=(m+s(m*m+c*D+vr))/2
    rem=s(3*h*h*n**2*y**2+15*sigma**6*n**3/36)
    cap=g+q*v**2+u**4/6
    dot=s((h*n*cap)**2+2*n*h**2*(K*v*u/h)**2+15*sigma**6*n*n*(v/h)**2/36)
    grad=h*(2*dot+2*sigma*s(T)*rem+rem**2)/4
    off=h*(g+y**4/6)
    trap=(sigma**3*s(15)*n*y/24+sigma**2*s((n*off)**2+2*n*(K*y*v)**2)/4
        +sigma*s(n)*K*y*v*v/s(2*iv.pi)/4)
    caprho=1-iv.exp(-(core+grad+trap))
    p=iv.exp((n-g)/2)*(g/n)**(R(n)/2)+iv.exp(R('.3')*y**2-y**4/24)/R('.54')
    assert g>n and y>=4
    return caprho.b,p.b
if __name__=='__main__':
    for U in ['.20','.17','.15','.13','.11','.09','.07','.05','.03','.01']:
        P,a,t=min((chernoff(i,j,U),i,j) for i in [25,30,35,40,45,50] for j in range(10,1600,40))
        print(U,float(P),a,t)
    for y,g in [('4',185),('4.4',205),('4.8',225),('5.2',245),('5.4',250)]:
        print(y,g,*[float(gate(y,g,u)[0]) for u in ('0','.1','.15','.2')],float(gate(y,g,0)[1]))
