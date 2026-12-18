"""Price the local support with the repaired static event and true movie tails."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from pathlib import Path
from mpmath import iv
import sys,json
home=Path(__file__).resolve().parent
root=home.parents[1]
old=root/'goal03r3'
sys.path.insert(0,str(old/'source_fix'))
import rebase
cal=rebase.install()
import enclose as enc
R=iv.mpf
iv.dps=50
def rr(x):return R(x.numerator)/x.denominator
def upper(x,scale=10**16):
    q=int((x*scale).b)+1
    assert R(q)/scale>x
    return F(q,scale)
def fr(v):return F(str(v))
def excess(t):
    for x,y,u,v,_ in cal.grid:
        if x<=t<=y:return ((y-t)*u+(t-x)*v)/(y-x)
    raise ValueError(t)
def tail(c):
    # Directly integrate positive-part option prices between adjacent strikes.
    grid={int(i):F(q['call']) for i,q in json.loads((home/'tails.json').read_text()).items()}
    start=int(c*100)
    assert start==c*100 and start in grid
    seq=sorted(t for t in grid if t>=start)
    assert seq[-1]==4000
    ans=R(0)
    for i,j in zip(seq,seq[1:]):
        a=R(i)/100;b=R(j)/100
        A=iv.exp(a);B=iv.exp(b)
        u,v=map(rr,[grid[i],grid[j]])
        direct=(v-u)/(B-A)
        ans+=(u-A*direct)*(b-a+1/A-1/B)+direct*(B-A+b-a)
    # From 40 to 122 use monotonicity. Beyond, the corrected stacked-clock tail.
    ans+=rr(grid[4000])*(82+iv.exp(-40))+R('1.8e-16')
    val=upper(ans)
    assert val<F(json.loads((home/'tails.json').read_text())[str(start)]['linear'])
    return val
def fmt(x):
    getcontext().prec=60
    return str(D(x.numerator)/D(x.denominator))
def compute():
    assert __debug__
    base=json.loads((old/'CERTIFICATE.json').read_text('utf8'),parse_float=str)
    raw=json.loads((old/'joint.txt').read_text('utf8').splitlines()[-1])
    x=base['certified_inputs']
    Dv=fr(json.loads((home.parent/'upper_a/price.json').read_text('utf8'))['Dv'])
    k=fr(x['B_drive_information_upper'])
    k0=fr(base['without_extra_fifth_column_assumption']['B_drive_information_upper'])
    fee=fr(x['A_log_tail_upper'])
    assert F(raw['folded']['ratio'])==F('3.266') and F(raw['folded']['fee'])<=fee
    assert F(raw['orbit']['basic_kappa'])<=k0 and F(raw['orbit']['kappa'])<=k
    coeff=list(map(F,('4.10','.30','1.65','3.24','4.58','.95')))
    for i,q in zip((enc.c,enc.tau,enc.limit,enc.d,enc.b,enc.omega),coeff):
        assert not (rr(q)>i or rr(q)<i)
    c,tau,limit,d,b,w=coeff
    S=excess(tau)
    loss=upper(2*rr(limit*S)/(1-iv.exp(-R('1.37'))))
    terms=dict(mixture=d*Dv,clock=d*loss,drive=b*k,mixture_tail=w*fee,fixed_tail=tail(c))
    normal=sum(terms.values())
    relaxed=normal+b*(k0-k)
    rebase.guard()
    return dict(c='4.10',tau='.30',S_upper=fmt(upper(rr(S))),deficit=fmt(loss),
        components={i:fmt(x) for i,x in terms.items()},B_upper=fmt(normal),basic_B_upper=fmt(relaxed))
if __name__=='__main__':
    enc.verify()
    r=compute()
    s=json.dumps(r,indent=2)+'\n'
    print(s)
    if '--emit' in sys.argv:(home/'price.json').write_bytes(s.encode())
    else:assert s==(home/'price.json').read_text('utf8')
