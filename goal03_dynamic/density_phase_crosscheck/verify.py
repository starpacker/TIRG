"""Signed endpoint checks, with direct L on 148 test words for the adjoint."""
from stream import *
from math import prod,factorial
import struct
sys.path.insert(0,str(here.parent/'density_phase_audit'))
import expand as ex
def up(v,down=False):
    m=10**20
    a=int(v*m//1)if down else ceil(v*m)
    return ('-'if a<0 else '')+str(abs(a)//m)+'.'+str(abs(a)%m).zfill(20)
def sq(x):
    assert x>=0
    a=10**30
    return F(isqrt(int((x.numerator*a*a-1)//x.denominator))+1,a)if x else F()
def sample(work):
    trial={bytes.fromhex(h):F(round(t*10**12),10**12)for h,_,t in get('density_adjoint4/g')}
    assert max(map(abs,trial.values()))<=1
    dual={H:v/prod(ex.Q[i]for i in H)for H,v in trial.items()}
    cases={}
    for n in (7,8):
        m=phase(f'rank{n}')['counts'][0]
        test=sorted(set(ex.low_words(n))|set(ex.extra(n)))
        with (work/f'rows{n}.bin').open('rb')as f:
            for H in test:
                l,r=0,m
                while l<r:
                    j=(l+r)//2;f.seek(72*j)
                    if f.read(n)<H:l=j+1
                    else:r=j
                f.seek(72*l);row=f.read(72)
                assert row[:n]==H
                z=F.from_float(struct.unpack_from('<d',row,16)[0])
                W=ex.mass(H)*sum(ex.Q[i]for i in H)
                inner=sum(v*dual[h] for h,v in ex.column(H,4).items()if len(h)<=4)
                assert (z*inner>=0 or abs(z)<F('1e-14'))
                # Dividing by the positive norm interval, use a separate
                # exact squared error inequality, no decimal sqrt here.
                e=F('1e-14')
                assert max(0,abs(z)-e)**2*W<=inner**2<=(abs(z)+e)**2*W
        cases[str(n)]=len(test)
    return cases
def test(z,B,Y):
    data=phase('bounds')
    low=get('density_phase_lowround/checked')
    old=get('density_extra_freq/forms')
    hi=get('density_high/exact')
    floor=F(1,4096)-F(hi['row_max'],hi['denominator'])
    assert floor>F(1,8192)
    E=sq(F(get('density_outer/combined')['normalization']['energy']))
    matrix=[[F(x)for x in row]for row in old['matrix']]
    w=sum(1/q for q in ex.Q)
    rows=entry=0
    R=T=max_ratio=Norm=W=V=U=J=K=F()
    for n in (7,8):
        x=z['stats'][str(n)]
        assert sum(c for _,_,_,c in x['hist'])==x['rows']==phase(f'rank{n}')['counts'][0]
        rows+=x['rows'];entry+=x['size']
        for j,(a,b,c,m)in enumerate(x['hist']):
            assert a>=0 and c>=0 and b*b<=a*c
            if not m:
                assert not(a or b or c)
                continue
            t,d,p=diag(n,j)
            den=p*G**2
            Norm+=F(a,G**2);K+=F(c,G**2)
            V+=a*t/den;U+=b*t/den
            J+=(d<0)*b*t/den
            max_ratio=max(max_ratio,abs(t/p))
            W+=a*t*abs(d)/(den*p)
        M=w**(n-1)/(n*F('2.974')**2)
        R+=M/factorial(n);T+=M*factorial(n)
    assert Norm<9 and rows<2**25 and entry<2**23
    f=F(512,2**53)
    eps=sq(rows)/G
    tx=eps+f*56*4*6*16000*sq(T)
    rx=eps+f*35*3500*sq(R)
    cr=rx*max_ratio*sq(Norm)
    rr=sq(entry)*sq(W)/Q+2*sq(get('density_high/checked')['source']['norm2'])*sq(rows)/(Q*G)
    shift=E*(F(low['negative'])+tx)
    checks=dict(norm=sq(Norm),trial=sq(K),direct=V,cross=U,below=J,rhs=rr,negative_error=tx,R_error=rx,cross_error=cr)
    assert data['high']=={j:up(x)for j,x in checks.items()}
    assert up(shift)==data['low_high_defect']
    errors=[]
    for i in range(5):
        err=F(sum((abs(10**6*a-c)+10**6*b)**2 for a,b,c in zip(old['rhs'][i],old['width'][i],Y[i],strict=True)),(X*Q)**2)
        cap=F(get('density_fenchel/correction')['residuals'][i])
        assert err<=cap*cap
        errors.append(cap)
    errors.append(sq(F(sum((a*X-b*G)**2 for a,b in zip(z['rhs'],Y[5],strict=True)),(Q*G*X)**2))+rr)
    A=[]
    for sign in [-1,1]:
        meta=data['cost'][str(sign)]
        H=[F(1)]+[F(t,10**5)for t in meta['parameters']]
        h=H[-1]
        assert h*sign>0
        f0=sum(a*b*v for a,r in zip(H,matrix)for b,v in zip(H,r))
        direct=f0+h*h*V+2*h*((1+H[3])*U+H[2]*J)
        cross=2*abs(h)*(abs(1+H[3])+abs(H[2]))*cr
        norm=sum(a*b*v for a,r in zip(H,B)for b,v in zip(H,r))/(X*X*Q)
        rem=sq(1/floor)*sum(abs(a)*v for a,v in zip(H,errors,strict=True))
        inverse=(sq(norm)+rem)**2
        delta=(direct+cross+inverse)/(4*k*abs(h))
        for key,v in [('direct',direct),('cross_error',cross),('inverse',inverse),('projected_charge',delta)]:
            assert up(v)==meta[key]
        val=F(low['center'][int(sign>0)])+sign*(delta+shift)
        A.append(up(val,down=sign<0))
    assert A==data['J_c_micro']
    return dict(grid=G,high_rows=rows,selected_entries=entry,energy=get('density_outer/combined')['normalization']['energy'],
                projected_error=up(errors[-1]),phase_c=A)
def verify(space,work):
    z=compressed()
    with np.load(work/'solution.npz')as f:
        x=f['c']
        assert x.dtype==np.float64 and np.max(abs(x))<16000
        assert sha256(x.tobytes()).hexdigest()==z['x_sha256']==get('density_phase_lowround/checked')['solution_sha256']
    assert z['grid']==G
    with library()as api:
        n=check_rows(api,space,work,z)
        B,Y=check_matrix(api,space,z)
    return dict(band_entries=n,adjoint=sample(work),**test(z,B,Y))
if __name__=='__main__':
    obj=verify(*map(Path,sys.argv[1:3]))
    print(json.dumps(obj,indent=1))
    out=here/'checked.json'
    if '--store'in sys.argv:
        with out.open('x')as g:json.dump(obj,g,indent=1);g.write('\n')
    else:assert json.loads(out.read_bytes())==obj
