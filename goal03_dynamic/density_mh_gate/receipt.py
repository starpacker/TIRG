"""Exact rational upward inversion for the two locked auxiliary single-field tests."""
from pathlib import Path
from fractions import Fraction as F
import json,zlib,sys,struct,hashlib,math
from functools import lru_cache
here=Path(__file__).resolve().parent
Z=F('.62632568')
def fmt(x,d=21):
    x=F(x)
    k=-(-x.numerator*10**d//x.denominator)
    return str(k//10**d)+'.'+str(k%10**d).zfill(d)
def ceildiv(x,y):return -(-x//y)
def ru(x,p=2):
    assert x>=0
    n=10**28
    a=ceildiv(x.numerator*n**p,x.denominator)
    if p==2:b=math.isqrt(a)
    else:
        lo,hi=0,1<<(a.bit_length()//p+2)
        while hi>lo+1:
            mid=(lo+hi)//2
            if mid**p>a:hi=mid
            else:lo=mid
        b=lo
    assert b**p<=a<(b+1)**p
    return F(b+int(b**p!=a),n)
def sha(x):return hashlib.sha256(x).hexdigest()
def rows(s):
    cert=json.loads((here/'locked.json').read_bytes())
    assert len(cert)==9
    for f,h in cert.items():assert sha((here/f).read_bytes().replace(b'\r\n',b'\n'))==h
    n,bs=[(128,8192),(512,65536)][s]
    d=(here/f'static{s}.jsonl').read_bytes().splitlines()
    assert len(d)==n
    with (here/f'static{s}.zblocks').open('rb')as f:
        for j,line in enumerate(d):
            meta=json.loads(line)
            size,=struct.unpack('<I',f.read(4))
            raw=zlib.decompress(f.read(size))
            assert (meta['test'],meta['block'],meta['N'])==(s,j,bs)
            assert meta['sha']==sha(raw)
            yield meta,raw
        assert f.read(1)==b''
# Round -log(1-t) up in units 2^-52, with t=.95*a/2^40.
U=1<<52
D=20<<40
@lru_cache(maxsize=1024)
def large(n):
    # log((1+y)/(1-y)), remainder bounded by the first omitted term times 1/(1-y^2).
    y=F(n,2*D-n)
    s=0;v=y
    for j in range(160):
        s+=v/(2*j+1);v*=y*y
        if v*U<1:break
    a=2*(s+v/((2*j+3)*(1-y*y)))
    return ceildiv(a.numerator*U,a.denominator)
def log_up(a):
    assert 0<=a<=1<<40
    if a==0:return 0
    n=19*a
    if n*100>D:return large(n)
    # t+t^2/2+t^3/3+t^4/(4*(1-t))
    return ceildiv(U*n*((12*D*D+6*n*D+4*n*n)*(D-n)+3*n**3),12*D**3*(D-n))
def good():
    total=logarithm=outside=uncertain=saturated=0
    for m,r in rows(0):
        a=struct.unpack('<8192Q',r)
        assert m['total']==sum(a) and m['saturated']==sum(z==1<<40 for z in a)
        logarithm+=sum(map(log_up,a))
        outside+=m['outside'];uncertain+=m['undecided'];saturated+=m['saturated']
        total+=sum(a)
    n=128*8192
    q=8*(F('9.5')+F(logarithm,U))/(n*F('.95')*Z)
    return dict(n=n,total=str(total),saturated=saturated,outside=outside,uncertain=uncertain,
                log_sum_up=str(logarithm),log_unit=str(U),excess_square=fmt(q),empirical_paid_weighted=fmt(F(total*8,n*(1<<40))))
def exp_lower(t,m=96):
    assert t>=0
    r=v=1
    for j in range(1,m+1):
        v=v*t/j
        r+=v
    return r
def cp_bernoulli(n,k):
    # At theta, P(Bin(n,theta)<=k) <= exp(-(n-k)*theta) sum((n theta)^j/j!,j<=k).
    # The polynomial can be summed as an integer after multiplying by k! times the denominator^k.
    assert 0<=k<=n
    if k==n:return F(1)
    def safe(a):
        p=F(a,10**16)
        t=(n-k)*p-F('8.5')
        if t<=0:return False
        return exp_lower(t,max(96,2*k+40))>=exp_lower(n*p,k)
    v=10**16
    if not safe(v):return F(1)
    u=0
    while v>u+1:
        x=(u+v)//2
        if safe(x):v=x
        else:u=x
    assert safe(v)
    return F(v,10**16)
def bad():
    hist=[0]*4
    which=[]
    for m,r in rows(1):
        assert len(r)==16384
        d=[0]*4;ii=[]
        for i,b in enumerate(r):
            for a in range(4):
                j=(b>>(2*a))&3
                d[j]+=1
                if j==3:ii.append(4*i+a)
        assert d==m['hist'] and ii==m['uncertain']
        if ii:which.append([m['block'],ii])
        hist=[x+y for x,y in zip(hist,d)]
    n=sum(hist)
    assert n==512*65536
    p=cp_bernoulli(n,hist[-1])
    return dict(n=n,hist=hist,which=which,p=fmt(p),weighted_power=fmt(F('9.5')*p/Z))
def support(a,b,U1,V1,W1):
    # Y(x) = sum E[K_i | x]. Power 1/2 outside; Cauchy over i contributes 4.
    u,v,w=map(F,(U1,V1,W1))
    h=10*F('1.29238e-6')+F('.175')*u+v*ru(F(a['excess_square']))
    tv=4*ru(w)*ru(F(b['weighted_power'])**5,6)
    return dict(uv3=[str(z) for z in (U1,V1,W1)],history=fmt(h),tv=fmt(tv))
def compute():
    a=good();b=bad()
    risk=1/exp_lower(F('9.5'))+1/exp_lower(F('8.5'))
    return dict(good=a,bad=b,added_risk_up=fmt(risk),
                initial=support(a,b,'.000532472','.001885874','.01298645'))
if __name__=='__main__':
    assert __debug__
    if '--test' in sys.argv:
        for k in [0,1,2,8,13]:
            print(k,fmt(cp_bernoulli(512*65536,k)))
        for a in [0,1,1000,1<<27,1<<31,1<<36,1<<38,1<<40]:
            assert 0<=log_up(a)-U*(-math.log1p(-19*a/D))<100 or (a*1900<=D)
        sys.exit()
    v=compute()
    path=here/'static.json'
    if '--save' in sys.argv:
        with path.open('xb') as f:f.write((json.dumps(v,indent=1)+'\n').encode())
    else:assert json.loads(path.read_bytes())==v
    print(json.dumps(v,indent=1))
