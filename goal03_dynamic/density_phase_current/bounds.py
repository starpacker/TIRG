"""Rational a posteriori price of the stationary c phase current."""
from grids import *
from math import factorial,ceil
sq=bl.root
Q,X=s.Q,s.X
def high(z):
    N=V=U=J=W=K=F()
    rowcount=entries=0
    dmax=0
    for n in (7,8):
        item=z['stats'][str(n)]
        rowcount+=item['rows'];entries+=item['size']
        assert sum(x[-1]for x in item['hist'])==item['rows']
        for j,(aa,ab,bb,count)in enumerate(item['hist']):
            if not count:continue
            assert aa>=0 and bb>=0 and aa*bb>=ab**2
            t,d,y=freq(n,j)
            a,b,c=[F(v,G**2)for v in (aa,ab,bb)]
            dmax=max(dmax,abs(t/y))
            N+=a;V+=a*t/y;U+=b*t/y
            if d<0:J+=b*t/y
            W+=a*t*abs(d)/y**2
            K+=c
    assert N<9 and entries<2**23
    # T is a fixed rounded source. Only the cross with L^*g requires the R margin.
    correction=sq(entries)*sq(W)/Q+sq(F(s.meta['norm2']))*sq(rowcount)*2/(Q*G)
    # Degree-dependent total masses for normalized orbit coefficients.
    total=sum(F(500,j) for j in s.q)
    assert total<F('3.27')
    mass=sum(factorial(n)*total**(n-1)/(n*F('2.974')**2)for n in (7,8))
    rem=sum(total**(n-1)/(factorial(n)*n*F('2.974')**2)for n in (7,8))
    fp=F(512,2**53)
    tr=sq(rowcount)/G
    tw=fp*56*4*6*16000*sq(mass)+tr
    rr=fp*35*3500*sq(rem)+tr
    return dict(norm=sq(N),trial=sq(K),direct=V,cross=U,below=J,
                rhs=correction,negative_error=tw,R_error=rr,cross_error=rr*dmax*sq(N))
def joint(z,h):
    A,M,E,*_=bl.assemble()
    m=np.zeros((6,6),dtype=object)
    m[:5,:5]=M[:5,:5]
    a=np.zeros_like(m)
    a[:5,:5]=A[:5,:5]
    a[5,5]=h['direct']
    a[5,:5]=[h['cross'],0,h['below'],h['cross'],0]
    a[:5,5]=a[5,:5]
    patch=bl.read('density_extra_freq/vectors')['inverse']+[z['inverse']]
    assert len(patch)==6 and all(len(t)==7959 for t in patch)
    for j,u in enumerate(patch):
        m[5,j]=m[j,5]=F(sum(i*v for i,v in zip(u,z['product'],strict=True)),X*X*Q)
    err=sq(F(sum((x*X-y*G)**2 for x,y in zip(z['rhs'],z['product'],strict=True)),(Q*G*X)**2))
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    w=E.copy()
    w[5]=(err+h['rhs'])*sq(1/floor)
    return a,m,w
def calculate(z):
    low=bl.read('density_phase_lowround/checked')
    assert z['x_sha256']==low['solution_sha256'] and G==z['grid']
    h=high(z)
    a,m,w=joint(z,h)
    limits=[]
    costs={}
    energy=sq(F(bl.read('density_outer/combined')['normalization']['energy']))
    shift=energy*(F(low['negative'])+h['negative_error'])
    for sign,coeff in zip((-1,1),[[-49482,-8767,-9561,8601,-34694],[-47887,-9168,-8954,8050,34694]]):
        zeta=np.array([F(1)]+[F(v,10**5)for v in coeff],dtype=object)
        t=zeta[5];assert t*sign>0
        direct=zeta@a@zeta
        rerr=2*abs(t)*h['cross_error']*(abs(1+zeta[3])+abs(zeta[2]))
        inverse=(sq(zeta@m@zeta)+abs(zeta)@w)**2
        delta=(direct+rerr+inverse)/(4*bl.k*abs(t))
        val=F(low['center'][int(sign>0)])+sign*(delta+shift)
        limits.append((bl.upward if sign>0 else bl.downward)(val))
        costs[str(sign)]=dict(parameters=coeff,direct=bl.upward(direct),cross_error=bl.upward(rerr),
                              inverse=bl.upward(inverse),projected_charge=bl.upward(delta))
    return dict(high={k:bl.upward(x)for k,x in h.items()},center=low['center'],low_high_defect=bl.upward(shift),
          cost=costs,J_c_micro=limits,scope='stationary derivative only, half the reversal difference slope',
          finite_lag=False,changes_KL=False,gate_D=False)
if __name__=='__main__':
    z=json.loads(gzip.decompress((root/'grids.json.gz').read_bytes()))
    if '--matrix'in sys.argv:
        assert s.exact_mv(Path(sys.argv[sys.argv.index('--matrix')+1]),[z['inverse']])[0]==z['product']
    obj=calculate(z)
    if (root/'bounds.json').is_file():assert json.loads((root/'bounds.json').read_bytes())==obj
    print(json.dumps(obj,indent=1))
