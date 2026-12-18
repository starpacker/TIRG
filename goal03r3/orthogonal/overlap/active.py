"""True-kernel consequence restricted to shifted-even test functions."""
from passive import R,S,iv
from harmonic import harmonic
from pathlib import Path
from hashlib import sha256
from functools import lru_cache
import csv
N=48
G=R(5)
rE=8*(R('.000106301158891')+R('495e-9'))
rO=8*(R('.000223980912069')+R('955e-9'))
r=S(rE**2+rO**2)
@lru_cache(None)
def data():
    p=Path(__file__).resolve().parents[3]/'research338/excess.csv'
    assert sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()=='efc19e764987a9a66c49cc918eaea1a7c718aacacda25f176b3b2eefb50b9c79'
    with p.open() as f:z={int(k):R(int(v))/10**36/64 for k,v in csv.reader(f)}
    assert len(z)==469 and min(z)==400 and max(z)==4700
    return z
@lru_cache(None)
def transfer(k):
    z=data()
    d=R(k)/100000
    gap=sum(z[i]*(S(R(k)/i)-S(R(k)/j)) for i,j in zip(list(z)[:-1],list(z)[1:]) if i>=k)
    gap+=z[max(z)]*S(R(k)/max(z))
    price=G*S(2*gap)
    c=[iv.exp(2*j*d) for j in range(N)]
    fee=2*r*price*S(sum(((iv.exp(d*j)-1)/(iv.exp(d)-1))**2 for j in range(N)))
    return c,fee
def point(k,beta,rho,eps):
    beta=R(beta)
    c,fee=transfer(k)
    assert beta*(c[-1]-1)<1
    p=sum(beta*u*u/(1-beta*(u-1)) for u in c)/N
    F=2*N*N*G*G*rho*eps/(1-rho)
    A=sum(c)+p/rho
    B=p*F
    value=(rE**2+rO**2/(1+beta))*A+B/A+fee
    return value,A,B,fee
def reference(k):
    v=R(2*k)/100000
    a=(iv.exp(N*v)-1)/(iv.exp(v)-1)
    b=2*G*G*data()[k]*(a-N)/(iv.exp(v)-1)
    return (a*r*r+b/a).b

if __name__=='__main__':
    rho,eps=harmonic()
    print('frozen full-space fee before tau',min(reference(k) for k in data()))
    for k in (500,520,540,560,580,600,620,640,660,680,700):
        v,b=min((point(k,R(i)/100,rho,eps)[0].b,i) for i in range(0,103,3))
        print(k,b/100,*[float(x.b) for x in point(k,R(b)/100,rho,eps)])
