"""Energy matrix for true K paths paired with a passive odd predictor."""
from active import *

def run(k,beta,p,rho,eps,N=N):
    beta,p=R(beta),R(p)
    d=R(k)/100000
    q=1/p
    assert p>1 and beta>0
    c=R(1)
    energy=R(0)
    A=B=R(0)
    fees=[]
    js=[]
    for j in range(N):
        assert beta*(p*c-1)<1
        w=beta*c*c/(1-beta*(p*c-1))
        js.append(w)
        A+=c
        B+=energy*c
        c*=iv.exp(2*d)
        fee=2*c*(1+q)**2*G**2*data()[k]/(c-q)**2
        energy+=fee
        fees.append(fee)
    w=sum(js)/N
    F=2*N*N*G*G*rho*eps/(1-rho)
    A+=w/rho
    B+=w*F
    return (rE**2+rO**2/(1+beta))*A+B/A,A,B,fees[0],fees[-1]
if __name__=='__main__':
    rho,eps=harmonic()
    for p in ('1.08','1.16','1.28','1.5','1.8','2.2'):
        z,k,i=min((run(k,R(i)/100,p,rho,eps)[0].b,k,i) for k in range(520,821,20) for i in range(6,80,5)
                  if (float(p)*__import__('math').exp(.00094*k)-1)*i/100<.95)
        print(p,k,i,*[float(x.b) for x in run(k,R(i)/100,p,rho,eps)])
