"""B conditional price. Run without arguments only after weakdual.joint is available."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,sys
import mixed
from mixed import here,np
sys.path.insert(0,str(here.parent/'increment'))
import flow
from mpmath import iv
R=iv.mpf
iv.dps=44
sq=iv.sqrt
# Entries include the full transfer for just the same-field functional.
charges={'.7':(14240,18650,66537),'.8':(8440,11130,43254),'.9':(5126,6847,29250),'1':(3191,4345,20328),
         '1.3':(3191,4345,7567),'1.7':(3191,4345,2563),'2':(3191,4345,1938)}
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
def primary():
    for line in (here/'freeze.sha256').read_text().splitlines():
        sha,f=line.split()
        data=(here/f).read_bytes()
        if f.endswith(('.py','.md')):data=data.replace(b'\r\n',b'\n')
        assert hashlib.sha256(data).hexdigest()==sha,f
    with np.load(here/'mean.npz') as a:
        assert len(set(a['sha']))==32 and all(len(str(k))==64 for k in a['sha'])
        assert np.max(np.abs(a['total']))<10*2**44*8192
        u=mixed.check(a,True)
    z=R(['1.273945','1.312916'])
    m=R('.0026')-(rr(u)+8*R('1.722529e-7'))/z
    assert m>R('.002493723')
    return m.a
def check_transfer():
    sys.path.insert(0,str(here.parent/'visible/shift'))
    import transfer
    assert transfer.fhigh()<R('.379824')
    for d,(e,o,x) in charges.items():
        v=transfer.quote(d)
        print('W-H transfer',d,v.b,flush=True)
        assert v<R(x)/10**9
def checks(cold):
    rng=np.random.default_rng(4690218)
    x=mixed.b.aux(rng,128)/np.sqrt(mixed.b.q)
    assert np.max(np.abs(mixed.density(x)-mixed.weak.density(x)[:,:,:16]))<1e-12
    # Each shell-pair magnitude occurs twice, related by complex conjugation.
    tri=np.minimum(mixed.b.tri,122-mixed.b.tri)
    assert tri.shape==(24,3)
    for i,n in enumerate((3,6,12)):
        assert len(set(tri[:,i]))==n
        assert (np.unique(tri[:,i],return_counts=True)[1]==24//n).all()
        pairs=np.delete(tri,i,axis=1)
        assert np.unique(pairs,axis=0,return_counts=True)[1].tolist()==[2]*12
    if cold:
        # Reconstruct all 32 blocks from the inputs. Never initialize with the stored sums.
        _,fn=mixed.b.force.prepare()
        data=[mixed.run(j,fn,True) for j in range(32)]
        with np.load(here/'mean.npz') as a:
            for k in ('j','total','sha','bad'):
                assert np.array_equal(a[k],np.array([b[k] for b in data])),k
        print('independent static block sums and row hashes identical')
    check_transfer()
def price(even,odd,verbose=True):
    assert min(F(even),F(odd))>=0
    base=primary()
    f2=sq(R('.002307456')**2+R('.002315679')**2)
    clip=R(4)**4/5**5*R('2.559')**5/8**4
    rows=[]
    for d,(te,to,delta) in charges.items():
        T=R(d)
        ae,ao=R(te)/10**9,R(to)/10**9
        if T>1:
            ae=sq(ae**2+R('.000000495')**2)
            ao=sq(ao**2+R('.000000955')**2)
        # Same-field expectation is averaged at prefix lengths 48,...,63.
        z=iv.exp(T/32)
        mult=sq(4*sum((z**i-1)/(z-1) for i in range(48,64)))
        residual=mult*sq((rr(even)+ae)**2+(rr(odd)+ao)**2)
        one=base-R(delta)/10**9-f2*(residual+clip)
        rows.append((one.a,d))
        if verbose:print('D, density RMS, projected price, W-H, same-field lower',d,*[float(v.b) for v in (residual,f2*(residual+clip),R(delta)/10**9,one.a)])
    best,D=max(rows)
    if verbose:print('best D, base, clip',D,float(base),float(clip.b))
    stop=best-sum(map(R,['.000069701','.000377222','.000466108']))
    if stop<=R('.0004406207'):raise ArithmeticError('not sharper than unweighted bound')
    return flow.endpoint(stop,verbose)
if __name__=='__main__':
    if '--checks' in sys.argv or '--cold' in sys.argv:
        primary()
        checks('--cold' in sys.argv)
    elif len(sys.argv)>1:
        assert len(sys.argv)==3
        print('sensitivity only, assumed T4 RMS even odd',*sys.argv[1:])
        price(*sys.argv[1:])
    else:
        import certificate
        assert Path(certificate.__file__).resolve()==here.parent/'weakdual/certificate.py'
        o,e=certificate.joint()
        price(e,o)
