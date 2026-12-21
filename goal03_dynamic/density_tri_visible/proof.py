"""Exact stationary correction on all output degrees, including five and six."""
from trial import *
from math import isqrt,prod,lcm,ceil
def high(x):
    y=ceil(x*10**24)
    return ('-'if y<0 else '')+str(abs(y)//10**24)+'.'+str(abs(y)%10**24).zfill(24)
def lo(x):
    y=high(-x)
    return y[1:] if y.startswith('-')else ('-'+y if F(y) else y)
def sqrt(x):
    m=isqrt(int(x*10**64))
    return F(m+int(m*m<x*10**64),10**32)
def read(a):return json.loads((here.parent/(a+'.json')).read_bytes())
def variance(d,b):
    a=Counter()
    parts=Counter()
    for h,x in d.items():
        if not h:continue
        t=z.orbit(h)*prod(z.q[i]for i in h)
        a[len(h),t]+=x*x*z.mul(h)*500**len(h)
    for (n,t),y in a.items():parts[n]+=F(y,t*b*b)
    return parts
def initial(S):
    den=lcm(*(v.denominator for v in S.values()))
    return {h:int(v*den)for h,v in S.items()},den
def check(audit=None):
    data=read('density_tri_visible/trial')
    sigma=F(read('density_mark_center/mass_checked')['sigma'])
    old=read('density_visible_sector/checked')['B']['cross']
    src=labels()
    assert list(src)==['P','J2']
    A=Counter();B=Counter()
    assert [bytes.fromhex(x) for x,*_ in data]==basis()
    for x,p,q in data:
        assert isinstance(p,int)and isinstance(q,int)
        for h,v in z.column(bytes.fromhex(x)).items():
            A[h]+=p*v;B[h]+=q*v
    if audit:audit(src,data,A,B)
    res={}
    def combine():
        yield 'P',src['P'],A
        yield 'J2',src['J2'],B
        S=Counter(src['P']);S.subtract(src['J2'])
        assert not S[b'']
        A.subtract(B)
        yield 'P_minus_J2',Counter({h:y for h,y in S.items() if y}),A
    for key,S,row in combine():
        raw,b=initial(S)
        vs=variance(raw,b)
        if key!='P_minus_J2':
            assert F(old['mean'])-F('1e-21')<S[b'']<=F(old['mean'])
        if key=='P':
            for j,k in [(2,'two'),(4,'four')]:assert F(old[k])-F('1e-21')<vs[j]<=F(old[k])
        den=b*scale*z.B
        C={H:y*b for H,y in row.items()}
        for H,y in raw.items():C[H]=C.get(H,0)+y*scale*z.B
        assert all(len(h)<=6 for h in C)
        m=F(C[b''],den)
        parts=variance(C,den)
        error=sigma*sqrt(sum(parts.values()))
        res[key]=dict(input_rows=len(S),output_rows=len(C),mean=high(S[b'']),raw_variance=high(sum(vs.values())),
               center=[lo(m),high(m)],rank_rms={j:high(sqrt(y))for j,y in sorted(parts.items())},
               cost=high(error),limits=[lo(m-error),high(m+error)])
        del C
    xl,xu=map(F,res['P_minus_J2']['limits'])
    assert xl<xu<0
    res['JF']=[lo(xl/2),high(xu/2)]
    L=F(res['P']['limits'][0])
    H=F(res['J2']['limits'][1])
    res['projected_U_lower']=lo(L+xu*xu/(4*H))
    res['projected_U_upper']=high(F(res['P']['limits'][1])+F(read('density_visible_sector/checked')['B']['unseen']))
    return json.loads(json.dumps(res))
if __name__=='__main__':
    val=check()
    assert {k:val[k]for k in ('P','J2')}==read('density_tri_visible/checked')
    print(json.dumps(val,indent=2))
    if '--store'in sys.argv:
        with (here/'joint.json').open('x')as t:json.dump(val,t,indent=1);t.write('\n')
    else:assert val==read('density_tri_visible/joint')
