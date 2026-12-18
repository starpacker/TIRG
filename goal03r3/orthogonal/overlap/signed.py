"""True K on a translated reflection subspace, with a passive odd predictor."""
from passive import R,S,h,n,s,q,Q,J,C4,offset,iv
from harmonic import harmonic
from active import data,N,G,rE,rO,r,reference
from functools import lru_cache

@lru_cache(None)
def excess(k):
    z=data()
    keys=list(z)
    assert keys==sorted(keys)
    d=R(k)/100000
    val=z[k]*d
    val+=2*sum(z[i]*(j-i)/100000 for i,j in zip(keys[:-1],keys[1:]) if i>=k)
    val+=20*z[keys[-1]]
    # A <= n 10^-7 Z^2, Z is dominated by chi-square(n).
    c=n*R('1e-7')
    assert c*900**2<10
    tail=c*c*iv.exp(-225)*R(2)**(R(n)/2+4)*n*(n+2)*(n+4)*(n+6)
    return z[k],(val+tail).b

def true_price(k,beta,p,rho,eps,penalty=None):
    beta,p=R(beta),R(p)
    assert beta>0 and p>1
    inv=1/p
    h2,gap=excess(k)
    a=iv.exp(R(2*k)/100000)
    c=R(1)
    energy=R(0)
    A=B=R(0)
    js=[]
    for j in range(N):
        assert beta*(p*c-1)<1
        js.append(beta*c*c/(1-beta*(p*c-1)))
        A+=c
        B+=energy*c
        c*=a
        # Bound v'_o-w' using Pinsker under the original passive input.
        pair=S(2*(j+1)*gap)+(1-inv)*S(h2)
        fee=2*G**2*(h2/c+c*pair**2/(c-inv)**2)
        energy+=fee
    w=sum(js)/N
    F=2*N*N*G*G*rho*eps/(1-rho)
    if penalty is None:
        A+=w/rho
        B+=w*F
    else:
        F*=4  # mass-reflected projection has sup norm at most 2G
        rpen=R(penalty)
        assert rpen>=1
        # For u^2+v^2=1 the coefficient of u multiplies sqrt(F+u^2/rho).
        # Introduce a dummy u' and pay F via rho*F times the matrix bound.
        xx=A+w/rho
        xy=w*S(N/(rho*rpen))
        yy=(A+w*N)/rpen
        B-=rho*F*A
        A=(xx+yy+S((xx-yy)**2+4*xy**2))/2
        B+=rho*F*A
        assert B>0
    R2=rE**2+rO**2/(1+beta)
    price=R2*A+B/A
    return price.b,A.b,B.b,w.b,R2.b

def search(rho,eps):
    import math
    best=[]
    for k in data():
        if k<480 or k>740 or k%4:continue
        a=math.exp(2*k/100000)
        C=[a**j for j in range(N)]
        h2,gap=(float(z.b) for z in excess(k))
        for i in range(101,191,3):
            p=i/100
            inv=1/p
            accum=b=0.
            for j,c in enumerate(C):
                b+=c*accum
                c*=a
                pair=math.sqrt(2*(j+1)*gap)+(1-inv)*math.sqrt(h2)
                accum+=50*(h2/c+c*pair**2/(c-inv)**2)
            for t in range(10,120,2):
                beta=t/100
                if beta*(p*C[-1]-1)>.99:break
                w=sum(beta*c*c/(1-beta*(p*c-1)) for c in C)/N
                A=sum(C)+w/float(rho)
                B=b+w*(2*N*N*25*float(rho)*float(eps)/(1-float(rho)))
                value=(float(rE.b)**2+float(rO.b)**2/(1+beta))*A+B/A
                best.append((value,k,p,beta))
    print('candidate only',min(best))
if __name__=='__main__':
    assert __debug__
    rho,eps=harmonic()
    for p in (None,'1','1.2','1.5','2','3','5','10','100'):
        print(p,*[float(z) for z in true_price(572,'.64','1.07',rho,eps,p)])
    for beta,p,k in [('.2','1.13',554),('.3','1.1',560),('.4','1.07',566)]:
        print('soft',beta,p,k,*[float(true_price(k,beta,p,rho,eps,z)[0]) for z in ('1','1.2','1.5','2','3','5')])
    print('original fee',min((reference(k),k) for k in data()))
    print('strict restricted',true_price(572,'.64','1.07',rho,eps)[0])
