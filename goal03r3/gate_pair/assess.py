"""Joint charge for gate and sign martingale. All values are upper endpoints."""
from pair import here,F
import pair,curved,sys,csv,hashlib
sys.path.insert(0,str(here.parent/'gate_moment'))
import quote_moment as old
from quote_moment import m,p,functional,iv,R,rr
cert=old.old.certificate
iv.dps=49
def check():
    assert __debug__
    import importlib.util as util
    spec=util.spec_from_file_location('static_replay',here/'rows.py')
    rows=util.module_from_spec(spec)
    spec.loader.exec_module(rows)
    assert rows.fixed.here==here.parent/'gate_soft'
    raw=(here/'freeze.sha256').read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(raw).hexdigest()=='7524c454b0d4216715ed339143155e69be91b785376a5717dc73f75db8ed248a'
    rows.verify()
    m.verify()
    # In the frozen pilot, max(0,F(x))/2 may return float 0.0 for x<=0.
    # Repeat the deterministic test with exact zeros in every positive part.
    path=here/'pair.py'
    code=path.read_text('utf-8-sig').replace('max(0,','max(F(0),')
    env={'__file__':str(path),'__name__':'rational_recheck'}
    exec(code,env)
    assert env['prices']==pair.prices
    env['verify']()
    curved.verify()
    cert.constants()
    risk=144*iv.exp(-16)
    print('added risk',risk.b)
    assert risk<R('.000016206')
    assert risk+R('.000132')<R('.00015')
def gate():
    with (here/'products.csv').open() as f: table=list(csv.reader(f))
    assert [int(r[0]) for r in table]==list(range(96))
    assert all(len(r)==25 and sum(map(int,r[15:21]))==4096 for r in table)
    assert sum(int(r[1]) for r in table)==83397 and sum(int(r[2]) for r in table)==10420
    assert len(set(r[22] for r in table))==96 and all(len(r[22])==64 for r in table)
    dif=max(float(r[23]) for r in table)
    err=max(float(r[24]) for r in table)
    print('max archival and Fourier differences',dif,err)
    assert dif<1e-8 and err<1e-10
    print('classes and ambiguous rows',*[sum(int(r[i]) for r in table) for i in range(15,22)])
    fees=[]
    charges=cert.layers()
    w,t=cert.correction()
    assert tuple(cert.scales)==(24,30,36)
    for i,c in enumerate(cert.scales):
        hits,total,v,z=(sum(int(row[j]) for row in table) for j in range(3+4*i,7+4*i))
        P=(iv.exp(R(v)/10**13)+iv.exp(R(z)/10**13))/2
        price=(w*(1-iv.exp((iv.log(P)-16)/cert.N))+R('.99')*t)*c/1000
        tail=sum(charges[u] for u in cert.levels[i:])+R('2.74')*R('4e-9')
        fees.append((16*(price+tail)).b)
        print('theta, products, excess, total',c,hits,total,v,z,price.b,tail.b,fees[-1])
    return min(fees)
def inputs():
    m.price.evaluate()
    dm,dg=m.price.estimate()
    with (m.scan.here/'prices.csv').open() as f: data=list(csv.reader(f))
    N=m.scan.n*m.scan.blocks
    assert N==8388608
    M=(R(sum(int(r[6]) for r in data))/(m.scan.scale*N)+dm).b
    G=(R(sum(int(r[8]) for r in data))/(m.scan.scale**2*N)+dg).b
    assert M<R('.000410521533') and G<R('2.175837807e-8')
    return M,G
def flow(M,G,gatefee,trace=True):
    assert pair.a==m.price.tau==F('.00035') and pair.b==F('.0018')
    assert pair.C==F('2.4') and pair.E==2
    x=F('.00042');y=F('1.8')
    assert x>pair.a and 4*pair.a*(x-pair.a)*y==x*x
    W=(rr(x)*M+rr(y)*G).b
    assert W<R('.000445')**2+R('.000198')**2
    root=iv.sqrt(W)
    from cubic import costs
    norm=costs()
    assert norm<R('26.364')
    assert R('.000005')*norm<2*iv.sqrt(root*R('4.26')/16000)
    LD=R('2.055')
    X=[R(1),R(0),R(0)]
    Y=[R(0),R(1),R(0)]
    o=[R(0),R(0),R(1)]
    heat=[R(0)]*3
    B=C=R(0)
    for k in range(27,43):
        for i in range(3):
            Q=rr(pair.a)*X[i]+rr(pair.b)*Y[i]+G*o[i]/(4*rr(pair.b))
            heat[i]+=Q+W*o[i]
            Y[i]+=12*(Q+LD/2*W*o[i])
            X[i]+=LD*M*o[i]
        u=m.price.shift(k)
        B+=R('3.37')*u**4/16000
        C+=R('.000005')*norm*u**2
    r=R('.12')
    cross=[C*(v/r+r*j)/2 for v,j in zip(X,o)]
    assert curved.C==F('.72')<pair.C
    flags=16*rr(curved.C)*W+rr(pair.E)*B
    A=[v+w+j*(B+flags+gatefee) for v,w,j in zip(heat,cross,o)]
    if trace:
        print('active second, heat, cross, B, flags, gate',W,heat[-1].b,cross[-1].b,B.b,flags.b,gatefee.b)
        print('initial D and D^2, dynamic',*[x.b for x in A])
    assert A[0]<R('.007') and A[1]<R('.034')
    return A[2].b
def assess():
    check()
    return flow(*inputs(),gate())
if __name__=='__main__':print('dynamic bound',assess())
