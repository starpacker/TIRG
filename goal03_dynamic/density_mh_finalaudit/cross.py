"""Read-only independent verification of the MH endpoint ledger, no auxiliary draws."""
import hashlib, itertools, json, math, struct, sys, zlib
from collections import Counter
from functools import lru_cache
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
getcontext().prec=85
folder=Path(__file__).resolve().parent
dynamic=folder.parent
old=dynamic.parent/'goal03r4_next'
gate=dynamic/'density_mh_gate'
def read(root,key):
    return json.loads((root/(key+'.json')).read_bytes(),parse_float=str)
def dyn(key):return read(dynamic,key)
def asd(x):
    x=F(x)
    return D(x.numerator)/x.denominator
def hs(data):return hashlib.sha256(data).hexdigest()
Z=F('.62632568')
def exp_floor(x,n=120):
    return sum((x**i/math.factorial(i) for i in range(n+1)),F())
def exp_ceiling(x):
    assert 0<=x<=F('1.37')
    err=x**121/math.factorial(121)/(1-x/122)
    return exp_floor(x)+err
def settle():
    prices=read(gate,'static')
    lock=read(gate,'locked')
    assert len(lock)==9
    for f,sha in lock.items():
        assert hs((gate/f).read_bytes().replace(b'\r\n',b'\n'))==sha
    small=Counter()
    large=Counter()
    digests=[]
    for j,count in enumerate((128,512)):
        rows=(gate/f'static{j}.jsonl').read_bytes().splitlines()
        assert len(rows)==count
        digest=hashlib.sha256()
        with (gate/f'static{j}.zblocks').open('rb')as fd:
            for i,line in enumerate(rows):
                obj=json.loads(line)
                assert (obj['block'],obj['test'],obj['N'])==(i,j,8192 if not j else 65536)
                size=int.from_bytes(fd.read(4),'little')
                raw=zlib.decompress(fd.read(size))
                assert hs(raw)==obj['sha']
                digest.update(raw)
                if not j:
                    block=struct.unpack('<8192Q',raw)
                    assert sum(block)==obj['total'] and block.count(2**40)==obj['saturated']
                    small.update(block)
                else:
                    assert len(raw)==16384
                    cp=Counter(raw)
                    assert [sum(m*sum((k>>s)&3==a for s in (0,2,4,6)) for k,m in cp.items())for a in range(4)]==obj['hist']
                    large.update(cp)
            assert fd.read()==b''
        digests.append(digest.hexdigest())
    # Independently enclose log sum via x^j/j. Lower cost than log per sample.
    N=1<<40
    assert max(small)<=N and sum(small.values())==2**20
    rscale=10**34
    def upper(n):
        if n==0:return 0
        power=rscale
        d=20*N
        a=19*n
        limit=16 if 100*a<d else 1230
        v=0
        for j in range(1,limit+1):
            power=(power*a+d-1)//d
            v+=(power+j-1)//j
        return v+1+(power*a)//((limit+1)*(d-a))
    log=F(sum(k*upper(i)for i,k in small.items()),rscale)
    a=prices['good']
    assert log<=F(int(a['log_sum_up']),int(a['log_unit']))
    assert 8*(F('9.5')+log)/(2**20*F('.95')*Z)<F(a['excess_square'])
    hist=[sum(m*sum((k>>s)&3==a for s in (0,2,4,6)) for k,m in large.items())for a in range(4)]
    b=prices['bad']
    assert hist==b['hist'] and sum(hist)==2**25 and hist[-1]==0
    # Zero observed uncertain marks. No Clopper-Pearson inversion needed.
    assert F(b['p'])>=F('8.5')/2**25
    assert F(b['weighted_power'])>=F('9.5')*F(b['p'])/Z
    return dict(blocks=[128,512],digest=digests,log_sum_upper=str(asd(log)),marked=hist,distinct=len(small))

def risk():
    base=read(old.parent/'goal03r3','CERTIFICATE')['without_extra_fifth_column_assumption']
    r=F(base['failure_union_upper'])
    assert r==F('.009438448')
    r+=F('.00045')+F('.000409')+F('.0005')+F('.000164296275')+F('1.4e-13')
    assert r==F(read(old,'third_bounds')['without_extra_fifth_column']['failure_union_upper'])
    r+=F('.000553')+F('.000274654')
    assert r==F(read(old,'fifth_bounds')['joint']['failure_union_upper'])
    for count,t,paid,extra in ((2,'9.2','.00020208','1e-30'),(11,'10','.0004994','0'),(11,'11.5','.00011144','0')):
        assert count/exp_floor(F(t))+F(extra)<F(paid)
        r+=F(paid)
    cost=F(read(gate,'static')['added_risk_up'])
    assert sum(1/exp_floor(F(k))for k in ('9.5','8.5'))<=cost
    return r+cost

def weights(joint):
    s=read(gate,'static')
    signed=dyn('density_mh_inject/signed/checked')
    full=dyn('density_mh_inject/checked')
    u,v,w=map(F,joint['support']['uv3'])
    for key,target in (('U',u),('V',v)):
        part=signed[key]
        assert F(part['both'])==target
        for arm in (['*']if key=='U'else 'AB'):
            assert min(F(part['zero'])/16+F(part[arm]['joint']),F(part['all'])/16+F(part[arm]['shared']))<=target
    assert w==F(full['tight']['W'])
    assert abs(F(full['full']['6'][-1])/16+15*F(full['nonzero']['flat']['6'][-1])/16+
               24*F(full['nonzero']['axis']['6'][-1])-w)<F('3e-18')
    hist=F(joint['support']['history'])
    left=hist-F('1.29238e-5')-F('.175')*u
    assert left>0 and left**2>=v*v*F(s['good']['excess_square'])
    charge=F(joint['support']['tv'])
    assert charge>0 and (charge/4)**6>=w**3*F(s['bad']['weighted_power'])**5
    assert charge+F('9.790348e-6')+F('6.421563e-9')==F(joint['removed_TV'])
    return hist

def rational_sqrt_top(x):
    den=10**42
    return F(1+math.isqrt(x.numerator*den*den//x.denominator),den)
def ellipsoid(row,H,arm):
    src=dyn('density_mh_visible/checked')[arm+'_affine']
    L,R=F(src['linear']),F(src['higher'])
    C=F('.000005680399225129')
    T=F(dyn('density_mh_visible/gate')['best']['affine']['P2'])
    a,b=map(F,(row['projection'],row['complement']))
    x=T*b/(T*b+(C-T)*a)
    assert 0<x<1 and 0<a<=b
    terms=[(F(),a*L),(b*R,-b*R),(b*H,(a/5-b)*H)]
    def one(l,h,add):
        rows=terms+add
        # Exact bisection to suggest affine tangents. Valid regardless of the slope sign.
        left,right=l,h
        for i in range(96):
            mid=(left+right)/2
            slope=sum(v/rational_sqrt_top(u+v*mid) for u,v in rows)
            if slope>0:left=mid
            else:right=mid
        t=(left+right)/2
        tangents=[(u,v,rational_sqrt_top(u+v*t))for u,v in rows]
        assert all(min(u+v*l,u+v*h)>=0 for u,v in rows)
        return max(sum((u+v*z+k*k)/(2*k) for u,v,k in tangents)for z in (l,h))
    m=max(one(0,x,[(b*C,(a-b)*C)]),
          one(x,1,[(F(),a*T),(b*(C-T),-b*(C-T))]))
    return m*m+F(row['affine_micro'])/10**6
def invert(q,n=180):
    l,h=F(0),F(1)
    for i in range(n):
        t=(l+h)/2
        if t/2+t*t/12+t**3/30>q:h=t
        else:l=t
    return h

def erf(t):
    # 85-digit numerical cross-check of response outside the exact ledger.
    pi=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825')
    return 2*sum((-1)**j*t**(2*j+1)/(math.factorial(j)*(2*j+1))for j in range(110))/pi.sqrt()
def cs(t):
    c=t.exp()
    return (c+1/c)/2,(c-1/c)/2
@lru_cache(None)
def extra(limit):
    out=F()
    for arm in ('A','B'):
        src=dyn('density_mh_visible/checked')[arm]['gaussian']
        p,q,r,s=(F(src[str(i)])*10**(4*i) for i in range(1,5))
        a=(r-p*q)/(q-p*p)
        b=a*p-q
        t=F(limit,10)
        assert 2*t>a and t*t-a*t+b>0
        # Choose a much finer rational point than cost.py. Check feasibility directly.
        rad=(4*t+a)**2-12*(2*a*t-b)
        w=(4*t+a+F(math.isqrt(10**72*rad.numerator//rad.denominator),10**36))/6
        p0=w*w-a*w+b
        assert w>t and p0>=2*(2*w-a)*(w-t)
        out=max(out,F('2.74')*(s-a*r+b*q)/(10000*2*p0*(2*w-a)))
    return asd(out)
@lru_cache(None)
def bellman(i):
    params=dyn('density_mh_prepmodes/trials')[i]
    table=dyn('density_mh_prepmodes/prices')['rows'][i]
    excess={int(k):D(t)*D('1e-60')for k,_,t in [x.split()for x in (old/'a_lower/cone/force.tsv').read_text().splitlines()[1:]]}
    excess[55]=D(0)
    C=cs(D('.30'))[0]/(2*(1-D('-1.37').exp()))
    K=(D('.30').exp()-D('-1.37').exp())/(1-D('-1.37').exp())
    A=D('8.548457').sqrt()
    gv=D(params['visible'])/100
    gb=D(params['complement'])/100
    assert gv>=gb>C>0
    ga=C*(1+A/(D(params['u'])/10**8))
    p=[D(0),D(0)]
    source=[D(0),D(0)]
    extra0=D(0)
    other=D(0)
    clock=D(0)
    for j in reversed(range(64)):
        if j<48:
            if j==47:p[0]+=ga
            for a in (0,1):
                m=D(params['m'][j][a])/10**8
                source[a]=max(source[a],p[a]*(1+m))
                if j:p[a]*=1+1/m
            if j==0:break
        else:p[0]+=gb
        duration=D('.55')*(64-j)/32
        t=(duration/2).sqrt()
        odd=500*K*erf(t)
        if j<48:even=D(1000)
        else:
            temp=(duration/2).exp()
            center=(temp+(temp*temp-1).sqrt()).ln()/(2*t)
            even=1000*K*(erf(center)-(erf(center+t)+erf(center-t))/2)
        nextp=[]
        for arm,amplitude in enumerate((even,odd)):
            a=p[arm]
            b=p[1-arm]
            k=params['cap'][j][arm]
            assert 20<=k<=55
            c,s=cs(D(k)/3200)
            v=a*c+b*s
            if j>=48 and not arm:v-=gb
            if j>=48 and arm:
                limit=params['qlimit'][j-48]
                v+=(gv-gb)*limit/10**5
                clock+=(gv-gb)*extra(limit)*(amplitude/(2*v))**2
            assert v>0
            ct,st=cs(D('.55')/32)
            paid=excess[k]*(a*st+b*ct)/32*(amplitude/(2*v))**2
            if j<48 and not arm:extra0+=paid
            else:other+=paid
            nextp.append(v)
        p=nextp
    initial=C*A*A/(1-C/ga)
    sources=source[0]*D('.697628544')+source[1]*D('3.141107333')
    subtotal=initial+sources+clock+other+extra0/(1-4*C*extra0/10**6)
    for field,value in [('affine_micro',subtotal),('source_micro',sources),('direction_micro',clock),
                        ('projection',C/(1-C/gv)),('complement',C/(1-C/gb))]:
        assert 0<=D(table[field])-value<=D('2e-12')
    return dict(visible=str(gv),complement=str(gb),micro=str(subtotal))
def endpoint(arm,d,H):
    prices=dyn('density_mh_prepmodes/prices')
    z,pick=min((ellipsoid(row,H,arm),i)for i,row in enumerate(prices['rows']))
    c=d['channels'][arm]
    assert z<=F(c['directional'])
    # Truncated Taylor lower gives a rational upper to a=1/(1-exp(-1.37)).
    e=exp_floor(F('1.37'))
    a=e/(e-1)
    K=F(prices['K'])
    assert K>1+a*(exp_ceiling(F('.30'))-1)
    assert F(c['Dcap'])>=z+K*F(d['removed_TV'])
    cap=F(c['Dcap'])
    s=read(old,'joint_fiber/price')
    S=F(s['S_upper'])
    J=F('.00007526458')
    label=dyn('density_mh_label/checked')
    k=F(label['B_drive_information_upper'])
    assert k==F(d['B_label'])
    if arm=='A':
        top=F('3.0061')*(cap+F('1.07')*a*S)+F('1.03901')*J
        raw=json.loads((old/'a_lower/layer/quote_layer.txt').read_text('utf8').strip().splitlines()[-1][8:])
        m,s2=F(raw['mean']),F(raw['second'])
    else:
        top=F('3.01')*(cap+F('2.74')*a*S)+F('4.59')*k+F('1.22')*J+F(s['components']['fixed_tail'])
        m,s2=F(label['B_mean_lower']),F(label['B_second'])
    I0,I1=map(F,c['I'])
    assert top<=I1
    P=c['trial']
    x,y,clip=map(F,(P['observable_mean_lower'],P['observable_second_upper'],P['clip']))
    assert 0<x<=m and 0<s2<=y and x*clip<y
    q=x*x/y
    assert I0<=sum(2*q**i/(2*i-1) for i in range(1,6))
    # Check against the sharper rational directional enclosure, before Dcap display rounding.
    mixture=(z+K*F(d['removed_TV']))*(1-1/exp_ceiling(F('1.37')))+F('1.07')*S
    assert F(c['mix_JS'])>=mixture
    j=F(c['JS_upper'])
    assert j>=F(c['mix_JS'])+(k if arm=='B'else 0)
    qq=invert(j)
    assert F(c['Q_upper'])>=qq and F(c['residual_upper'])>=qq-q
    assert F(c['J_residual_upper'])>=qq-q+3*(1+x*clip/y)**2*F('1.1e-72')
    assert F(c['J_transferred'][0])<=I0-F('1.8e-16')
    assert F(c['J_transferred'][1])>=I1+F('1.1e-19')
    return dict(chosen_row_0_based=pick,bellman_check=bellman(pick),directional=str(asd(z)),KL_upper=str(asd(top)),
                corrected_mixture_JS=str(asd(mixture)),Q_upper=str(asd(qq)))
def main():
    assert __debug__
    d=read(gate,'joint')
    a=settle()
    r=risk()
    assert r==F(d['discrete_failure_union_upper'])
    h=weights(d)
    result={k:endpoint(k,d,h)for k in 'AB'}
    aa,ab=map(D,d['channels']['A']['I'])
    ba,bb=map(D,d['channels']['B']['I'])
    low=(aa/(bb*bb)).ln()
    high=(ab/(ba*ba)).ln()
    for name,number in zip(('ln_low','ln_high','width'),(low,high,high-low)):
        assert abs(D(d['contrast'][name])-number)<D('1e-54')
    result.update(static=a,union=str(asd(r)),contrast=[str(low),str(high),str(high-low)])
    return result
if __name__=='__main__':
    result=main()
    print(json.dumps(result,indent=2))
    file=folder/'checked.json'
    if '--write' in sys.argv:
        with file.open('x')as fp:json.dump(result,fp,indent=2);fp.write('\n')
    elif file.exists():
        assert result==json.loads(file.read_bytes())
