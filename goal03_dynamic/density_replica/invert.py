"""One-sided product inversion, integer log lower then rational exponential lower."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,zlib,struct,sys
base=Path(__file__).resolve().parent
U=1<<56
def log_lower(x,d):
    # 2(atanh y), y=x/(2d+x).
    y=x*U//(2*d+x)
    s=v=0
    a=y
    for k in range(44):
        s+=2*a//(2*k+1)
        a=a*y*y//(U*U)
        if not a:break
    return s
def fmt(x,up=False,d=20):
    v=x.numerator*10**d
    u=x.denominator
    a=-(-v//u) if up else v//u
    assert a>=0
    return str(a//10**d)+'.'+str(a%10**d).zfill(d)
def expo(t):
    assert t>=0
    s=v=F(1)
    for j in range(1,40):
        v=v*t/j;s+=v
    return s
def one(arm):
    records=json.loads((base/'records.json').read_bytes())[arm]
    data=zlib.decompress((base/('replica%d.z'%arm)).read_bytes())
    assert len(records)==128 and len(data)==len(records)*4096
    for i,h in enumerate(records):
        assert hashlib.sha256(data[4096*i:4096*(i+1)]).hexdigest()==h
    col=list(zip(*struct.iter_unpack('<II',data)))
    cost={}
    for tag,Z,t,l in zip(['plus','minus'],col,[12,7],[7,14]):
        n=len(Z)
        total=sum(log_lower(t*x,100<<24)for x in Z)
        q=max(F(),F(total-9*U,n*U))
        low=(expo(q)-1)*100/t
        norm=F('1.028258800444136230504')
        x=low/(l*norm)
        assert 0<=x<1
        loss=l*sum(x**j/j for j in range(1,21))
        cost[tag]=dict(n=n,scaled_log_sum=str(total),scaled_sum=str(sum(Z)),empirical=fmt(F(sum(Z),n<<24)),
            lower=fmt(low),lambda_loss=l,mmse_before_information=fmt(loss))
    return cost
if __name__=='__main__':
    price={c:one(i) for i,c in enumerate('AB')}
    price['added_joint_risk']=fmt(4/expo(F(9)),True)
    p=base/'loss.json'
    if '--save' in sys.argv:p.open('xb').write((json.dumps(price,indent=1)+'\n').encode())
    else:assert json.loads(p.read_bytes())==price
    print(json.dumps(price,indent=1))
