"""Independent small-space verification of clipping and virtual flag transfer."""
from fractions import Fraction as F
from itertools import product
from mpmath import iv,mp
iv.dps=50
mp.dps=55
R=iv.mpf
def rational():
    # Finite exact source and three flag costs at each state.
    theta=F(3,100); B=theta*F(99,100); gamma=F(628,1000)
    nu=(F(1,6),F(1,3),F(1,2))
    q=(F(2,5),F(1,2),F(1))
    ps=(F(1,20),F(1,100),F(1,4))
    costs=[[F(25,1000),F(10,1000),F(3,1000)],
           [F(7,1000),F(4,1000),F(2,1000)],
           [F(12,100),F(9,100),F(6,100)]]
    Ts=[F(2,100),F(3,100),F(4,100)]
    numeric=[];mean=truth=bounded=F(0)
    for x in range(3):
        p=ps[x];s=min(F(1),8*p)
        A=max(0,min(q[x]*Ts[x],B)-s*B)/(1-s) if s<1 else F(0)
        L=s*(B-A)
        H=[min(q[x]*gamma*min(costs[x][:h]),L) for h in (1,2,3)]
        expected=A+H[-1]
        C=min(q[x]*Ts[x],q[x]*gamma*min(costs[x]))
        assert min(B,C)<=expected<=B
        truth+=nu[x]*C
        bounded+=nu[x]*max(0,q[x]*Ts[x]-B)
        mean+=nu[x]*expected
        conditional=[]
        for prob,hit,pick in ((1-s,0,0),(s-p,1,0),(p,1,1)):
            Z=[A+hit*h/s-pick*(h-H[-1])/p for h in H[:2]]
            assert max(Z)<=B
            numeric.append((nu[x]*prob,*Z))
            conditional.append((prob,*Z))
        for k in (1,2):assert sum(a[0]*a[k] for a in conditional)==expected
    exact=sum(a[0]*b[0]*sum((1-a[k]/theta)*(1-b[k]/theta) for k in (1,2))/2
              for a,b in product(numeric,repeat=2))
    assert exact==(1-mean/theta)**2 and truth<=mean+bounded
    print('exact finite trigger price, conditional mean, clipped excess, product',truth,mean,bounded,exact)
def flags():
    # t=0 Gaussian transfer reduces to identity for arbitrary equal proposals.
    p=[R(1)/6,R(1)/3,R(1)/2]
    beta=[R('.67'),R('.95'),R('.81')]
    alphas=[[R('.75'),R('.97'),R('.74')],[R('.70'),R('.94'),R('.84')]]
    def E(v):return sum(a*b for a,b in zip(p,v))
    d=[[iv.log(a/b) for a,b in zip(x,beta)] for x in alphas]
    C=R('2.74')
    M=iv.sqrt(E([max(abs(x).b for x in col)**2 for col in zip(*d)]))
    mu=max(abs(E(row)).b for row in d)
    accepted=E([b*max(R(0),*[-x for x in col]) for b,col in zip(beta,zip(*d))])
    r=min((1-E(row)).a for row in alphas)
    s=1-E(beta)
    T=accepted+s*min(C,-iv.log(r/s))
    W=M+C*(mu+M)/2/(1-iv.exp(-C))
    assert T>accepted and T<W
    print('finite virtual rejection with equal proposals',T.b,W.b)
def gaussian():
    # q_s=N(st,1), beta=b, alpha_s=min(1,b exp(delta+s*aY)).
    # Compare the closed expressions to split deterministic quadrature.
    phi=lambda x:mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)
    D=lambda x,t:mp.ncdf(mp.sqrt(2)*mp.erfinv(2*x-1)+t)
    C=mp.mpf('2.74')
    for row in (('.92','.01','.004','.04'),('.81','.15','.02','.15'),('.65','.4','.09','.32')):
        b,a,delta,t=map(mp.mpf,row)
        h=-(mp.log(b)+delta)/a
        r=1-mp.ncdf(t-h)-b*mp.exp(delta+a*t+a*a/2)*mp.ncdf(h-t-a)
        rej=(1-b)*max(0,min(C,-mp.log(r/(1-b))))
        y0=delta/a; y1=(C+delta)/a
        acc=2*b*(a*(phi(y0)-phi(y1))-delta*(mp.ncdf(y1)-mp.ncdf(y0))+C*mp.ncdf(-y1))
        acc2=2*b*mp.quad(lambda x:phi(x)*min(C,max(0,a*x-delta)),[0,y0,y1,mp.inf])
        r2=mp.quad(lambda x:phi(x-t)*(1-min(1,b*mp.exp(delta+a*x))),[-mp.inf,h,mp.inf])
        M=mp.sqrt(a*a+delta*delta+2*a*delta*mp.sqrt(2/mp.pi))
        H=(delta+M*(mp.exp(t*t/2)+mp.sqrt(mp.expm1(t*t))))/2
        W=M+C*D(H/(1-mp.exp(-C)),t)
        T=acc+rej
        assert 0<rej and T<W and abs(r-r2)+abs(acc-acc2)<mp.mpf('1e-40')
        print('Gaussian t, acceptance, rejection, total, upper, numerical error',
              *(mp.nstr(v,12) for v in (t,acc,rej,T,W,abs(r-r2)+abs(acc-acc2))))
if __name__=='__main__':rational();flags();gaussian()
