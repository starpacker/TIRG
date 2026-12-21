"""Independent weighted replay. Read the checked inputs of density_hist_extend."""
from audit import *
import numpy as np
sys.path.insert(0,str(proj/'density_hist_extend'))
import data as src
G=10**18;D=10**12
def matrix(space,weights):
    # Symmetric lower triangle streamed once, above-diagonal contribution by transposition.
    R=2**20
    X=np.array(weights,np.int64).T
    limbs=[X%R,(X//R)%R,(X//(R**2))%R,X//(R**3)]
    assert max(abs(v).max()for v in limbs)<R
    assert 3*size*R*R<2**62
    out=np.zeros((6,size,len(weights)),np.int64)
    digest=hashlib.sha256()
    with (space/'mat').open('rb')as fp:
        for i in range(0,size,96):
            m=min(size-i,96)
            data=fp.read(m*size*8)
            digest.update(data)
            a=np.frombuffer(data,'<i8').reshape(m,size)[:,:i+m].copy()
            assert abs(a).max()<2**50
            for u in range(3):
                v=a%R if u<2 else a
                assert abs(v).max()<R
                for j,x in enumerate(limbs):
                    out[u+j,i:i+m]+=v@x[:i+m]
                for u0 in range(m):v[u0,i+u0]=0
                for j,x in enumerate(limbs):
                    out[u+j,:i+m]+=v.T@x[i:i+m]
                if u<2:a//=R
        assert not fp.read(1)
    assert digest.hexdigest()==rd('density_high/exact.json')['matrix_sha256']
    return sum(v.astype(object)*R**j for j,v in enumerate(out)).T.tolist()
def check(name,x):
    assert F(name)==ceil24(x),(name,float(x),float(F(name)-x))
def root(x):
    a=isqrt(x*10**60//1)
    return F(a+int(a*a<x*10**60),10**30)
def q(r,n=0):
    m=144*c-b
    h=(k-c)*r
    if r>144:h+=ell*r*((1-c/k)if n<9 else 1)
    return m+h
@cache
def form(p):
    dv=F(abs(p),500)
    nu=144+F(p,500)
    a=F(p,500)+(ell/k)*nu*(p>0)
    R=isqrt((10**40*a*a/dv)//1)
    return a/dv,R if p>0 else -R,q(nu)
def covers(work):
    words=src.wordlist(work)
    raw=src.setting(work)
    assert len(words)==len(raw)==299369
    # Reassign every stored row independently from its mode multiset.
    for h,(p,w,rr)in zip(words,raw,strict=True):
        assert int(p)+72000==sum(rate[i]for i in h)
        assert q(nu(h))>0
        assert len(h)<9 or not w
    return raw.tolist()
def off(work,cam,tag,rec,tau):
    data=rd(work/(cam+'.json.gz'))
    assert data==rd('density_hist_extend/'+cam+'.json.gz')
    m=rd('density_hist_sign/checked.json')[cam][tag]
    S=Counter()
    j=0 if tag=='plus'else 3
    counts=Counter()
    for h,o,*w in data:
        a=bytes.fromhex(h);n=len(a)
        assert nu(a)>144
        counts[n,(sum(rate[i]-1487 for i in a)//4500)]+=o
        if n==7:continue
        t=prod(factorial(i)for i in Counter(a).values())*(48//o)
        signed,e,envelope=w[j:j+3]
        S[n,0]+=t*max(abs(signed)-e,0)**2
        S[n,1]+=t*envelope**2
    assert dict(counts)=={(n,r):v for n,r,v in rd('density_hist_scale/census.json')['counts']}
    seven=rd('density_hist_seven/'+cam+'.json')[tag]['nums']
    terms=[sum(F(m,3*10**36)/q(18*i+F(1487*7,500))for i,m in enumerate(seven)if i>=11)]
    for n in range(8,13):
        M=F(m['high_signed'][n-8])-F(S[n,0],3*10**36)
        N=F(m['high_envelope'][n-8])-F(S[n,1],3*10**36)
        assert M>=0 and N>=0
        check(rec['unscaled_mass_pairs'][str(n)][0],M)
        check(rec['unscaled_mass_pairs'][str(n)][1],N)
        r=F(1487*n,500)+9*max(h+2 for d,h in counts if n==d)
        terms.append(min(M,N)/q(r,n))
    for i,h in enumerate(terms,7):check(rec['by_rank'][str(i)],tau*h/4)
    return sum(terms)*tau/4
def run(work,space):
    p=rd(work/'polar.json.gz')
    assert p==rd('density_hist_scale/polar.json.gz')
    assert F(p['C'])==F(rd('density_scale_check/polar.json')['C'])
    check0=rd('density_hist_scale/scale.json')
    frames=list(src.records())
    def trial(c,t):
        v=np.frombuffer(gzip.decompress((scale/f'301{c}{t}.gz').read_bytes()),'<i8')
        assert len(v)==299369+size+1
        return v.tolist()
    trial4=[trial(a,t)for a,t in frames]
    axes=matrix(space,[v[-size-1:-1]for v in trial4])
    print('matrix passed',flush=True)
    tbl=covers(work)
    reference=rd('density_hist_radius/357.json')
    forms=rd('density_hist_radius/357_forms.json.gz')
    v0=[D,*reference['point']]
    adj=2*(c-k)*D**2/G
    assert adj.denominator==1
    num=[sum(x*w for x,w in zip(v0,row))+int(adj)*a for row,a in zip(zip(*forms['rhs']),p['tg'])]
    er=[sum(abs(x)*w for x,w in zip(v0,row))-int(adj)*a for row,a in zip(zip(*forms['width']),p['error'])]
    assert min(er)>=0
    out={}
    for (cam,tag),v,u in zip(frames,trial4,axes,strict=True):
        rec=check0[cam][tag]; y=v[:len(tbl)];x=v[len(tbl):-1]
        tau=F(v[-1],D);assert tau==F(rec['tau'])and tau>0
        ref,_,_,f=src.target(work,cam,tag)
        rhs=num.copy();rad=er.copy()
        with (work/'edges.bin').open('rb')as fp:
            while buf:=fp.read(2**20):
                for i,j,w in struct.iter_unpack('<iiq',buf):
                    rhs[j]+=D*y[i]*w
                    rad[j]+=D*abs(y[i])
        quad=F(sum(xx*uu for xx,uu in zip(x,u)),G**2*P)
        err2=F(sum((abs(a-r*(D**2//G))+e)**2 for a,r,e in zip(rhs,u,rad,strict=True)),P**2*D**4)
        inv=(root(quad)+root(8192)*root(err2))**2
        for j,t in [('quad',quad),('inverse',inv),('defect',root(err2))]:check(rec[j],t)
        cost=Counter(); diag=Counter()
        cross=0
        for i,((a,z,zerr),w)in enumerate(zip(tbl,y,strict=True)):
            d0,mark,weight=form(a)
            t0,t1=map(int,f[i])
            delta=v[-1]*(t0*10000)-w*mark
            pad=v[-1]*(t1*10000)+abs(w)
            cost[a]+=(abs(delta)+pad)**2
            cross+=w*z+abs(w)*zerr
            diag[a]+=w*w
        xx=[sum(F(v0,10**64)/form(a)[2]/(4*tau)for a,v0 in cost.items()if (a>0)==i)for i in [False,True]]
        direct=F(reference['raw'])+4*(c-k)*F(p['C'])+F(2*cross,10**29)+sum(form(a)[0]*m for a,m in diag.items())/D**2
        band=(direct+inv)/(4*c*tau)
        extra=off(work,cam,tag,rec,tau)
        full=ref+band+sum(xx)+extra
        for j,t in [('direct',direct),('center',ref),('band',band),('other',extra),('actual_fourth',full)]:check(rec[j],t)
        for a,z in zip(rec['known'],xx):check(a,z)
        out[cam+'_'+tag]=dict(price=rec['actual_fourth'],squared_grid_defect=str(ceil24(err2)),observed_rows=len(y))
        print(cam,tag,rec['actual_fourth'],flush=True)
    return out
if __name__=='__main__':
    result=run(*map(Path,sys.argv[1:3]))
    path=here/'replay.json'
    if path.exists():assert json.loads(path.read_bytes())==result
    else:
        with path.open('x')as fp:json.dump(result,fp,indent=1);fp.write('\n')
