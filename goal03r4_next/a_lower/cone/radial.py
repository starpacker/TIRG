"""Integer tail arithmetic. Radius and direction are independent under gamma_2."""
from force import here,F,unit,first,last,isqrt,ceil,lru_cache
from cap import verify,iv,R,base
from math import prod
import time
G=10**5
W=10**200
k0=1<<16
# exp(-x) via degree 5 and degree 6 before 16 squarings.
def expneg(i):
    d=G*k0
    a=720*d**6-720*i*d**5+360*i*i*d**4-120*i**3*d**3+30*i**4*d**2-6*i**5*d
    b=720*d**6
    lo=a*W//b
    hi=((a+i**6)*W+b-1)//b
    assert 0<lo<=hi<=W
    for j in range(16):
        lo=lo*lo//W
        hi=(hi*hi+W-1)//W
    return lo,hi
# w_j=2^(j+1)/(2j+1)!!, j=0..62.
den=prod(range(1,126,2))*G**62
coef=[den*2**(j+1)//(prod(range(1,2*j+2,2))*G**j) for j in range(63)]
@lru_cache(32768)
def cdf(i):
    # Returns lower and upper for Q_123 and upper for Q_127 in units e-60.
    if i>340*G:
        a,b,c=cdf(340*G)
        return 0,b,c
    y=coef[60]
    for q in coef[59::-1]:y=y*i+q
    z=y+i**61*(coef[61]+i*coef[62])
    lo,hi=expneg(i)
    # 1/pi between nlo/T and nhi/T.
    a=isqrt((i*W*W*nlo)//(G*T))
    b=isqrt((i*W*W*nhi)//(G*T))+1
    # Mills bounds on erfc(sqrt(x)) after factoring exp(-x)*sqrt(x/pi).
    bottom=(y*(2*i+G)+2*G*den)*lo*a*unit//((2*i+G)*den*W*W)
    d=i*den*W*W
    def upper(v):
        return ((v*i+G*den)*hi*b*unit+d-1)//d
    p=upper(y)
    assert 0<=bottom<=p
    return bottom,p,upper(z)
T=10**45
nlo=318309886183790671537767526745028724068919291
nhi=nlo+1
def compute(k,atoms):
    P=E=0
    for t,m in atoms:
        # i/G <= sqrt((k/100)/(4*a)) < (i+1)/G, a = (t/base)^2 / 156250.
        i=isqrt((k*156250*base**2*G**2)//(400*t*t))
        assert i>0
        _,p,s=cdf(i)
        vl=cdf(i+1)[0]
        # Exact upper for a*123*125*Q_127 - k/100*Q_123.
        e=t*t*123*125*s*100-k*156250*base**2*vl
        assert e>=0
        P+=m*p
        E+=m*e
    B=10**40
    factor=F(3467,1000*B)
    return min(unit,ceil(factor*P)),ceil(factor*E/(100*156250*base**2))
def table():
    start=time.perf_counter()
    assert R(nlo)/T<1/iv.pi<R(nhi)/T
    assert iv.exp(R('1.5'))/R('1.29299006848')<R('3.467')
    atoms=[(t,int(w*10**40)) for t,w in verify().items()]
    assert sum(m for t,m in atoms)==10**40
    rows=['k\tP_times_1e60\texcess_times_1e60']
    p=e=unit
    for k in range(first,last+1):
        a,b=compute(k,atoms)
        p,e=min(p,a),min(e,b)
        rows.append(f'{k}\t{p}\t{e}')
        if k%10==0:print('D hundredths, P, E',k,p/unit,e/unit,flush=True)
    print('elapsed',time.perf_counter()-start)
    return '\n'.join(rows)+'\n'
if __name__=='__main__':
    import sys
    assert __debug__
    data=table().encode('ascii')
    if sys.argv[1:]==['--save']:(here/'force.tsv').write_bytes(data)
    else:
        assert data==(here/'force.tsv').read_bytes().replace(b'\r\n',b'\n')
        print('table reproduced')
