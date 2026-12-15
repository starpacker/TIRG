"""Redundant direct checks on cold fields and a comparison only after cold completion."""
from pathlib import Path
from itertools import product
import sys,os,hashlib,subprocess,io,json
from guard import cap_cpus,np

here=Path(__file__).resolve().parent
rev='a260a2e4e4c2ee398c1d2bcb80914a3c4ab1bff0'

def compare(work):
    data=json.loads((work/'complete.json').read_text())
    out={}
    for f,sha in data['outputs'].items():
        raw=(work/'goal03r22'/f).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==sha
        old=subprocess.check_output(['git','cat-file','blob',rev+':goal03r22/'+f],cwd=here)
        a,b=np.load(io.BytesIO(raw)),np.load(io.BytesIO(old))
        out[f]=dict(new=sha,old=hashlib.sha256(old).hexdigest())
        for k in (a.files if f.endswith('.npz') else [None]):
            x,y=(a[k],b[k]) if k else (a,b)
            assert x.shape==y.shape
            out[f][k or 'array']=dict(shape=list(x.shape),max_abs=float(abs(x-y).max()),
                max_relative=float(np.max(abs(x-y)/np.maximum(1e-300,abs(y)))),
                unequal=int(np.sum(x!=y)),greater=int(np.sum(x>y)),less=int(np.sum(x<y)))
    print(json.dumps(out,indent=2),flush=True)

def direct(work):
    sys.path.insert(0,str(work/'goal03r21'))
    import price,force,tensors,mixed
    from scipy.linalg import eigvalsh
    stage=work/'goal03r22'
    rows=np.column_stack([np.load(stage/(f+'.npy')) for f in ('static','sharp','high')])
    seed=int((stage/'seed.txt').read_text(),16)
    # The sample selection serves only redundancy checks and never affects prices.
    subset=np.unique(np.r_[0,511,512,180223,rows.argmin(0),rows.argmax(0)])
    fields={}
    for block in np.unique(subset//512):
        rng=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(int(block),)))
        z=np.stack([mixed.gsample(rng) for _ in range(512)])
        for i in subset[subset//512==block]:
            fields[i]=z[i%512]
    # Use ungrouped third/fourth kernels and direct singular values.
    maps=mixed.noise(1+.4*mixed.k)
    costs=force.setup(maps)
    src=tensors.source()
    a3=tensors.projection(src,3)[0]
    f5,f4=tensors.rates(src)
    assert f5<.0000273
    # Independent Fourier physical quadrature, full bilinear tensor, direct
    # complex Hermitian spectra instead of real-form lower triangle routines.
    K=np.array(mixed.k)
    q=K+2.974
    Q=np.sqrt(q[:,None]*q[None,:])
    u=np.array(mixed.u)
    shells=[np.flatnonzero(K==k) for k in (9,18,45)]
    i=np.sort(np.concatenate(shells))
    wi=sum((K[i]==r)*d/n for r,d,n in zip((9,18,45),(.00105006,.00125120,.00355730),(6,12,24)))/.00585856
    tris=[v for v in product(*shells) if not any(u[list(v)].sum(0))]
    assert len(tris)==24
    def idx(x):return (x%19)@np.array([361,19,1])
    loc=idx(u)
    diff=idx(u[:,None,:]-u[None,:,:])
    d2=9*np.sum((u[:,None,:]-u[None,:,:])**2,axis=2)
    second=u[i,None,None,:]-u[None,:,None,:]-u[None,None,:,:]
    lookup=idx(second)
    vol=.02*(K[None,:,None]+K[None,None,:]-K[i,None,None])*(lookup==0)
    def gram(M):
        limit=((np.diag(M).real+abs(np.diag(M[:,::-1])))/2)**(1/3)
        v=np.sqrt(limit*wi)
        P=v[None,:]*M*v[:,None]
        r=np.linalg.norm(np.linalg.matrix_power(P,8),ord=np.inf)**(3/64)
        assert r+1e-12>=eigvalsh(P)[-1]**(3/8)
        return r
    def fft(a):
        f=np.zeros(19**3,complex);f[loc]=a
        return f,np.fft.ifftn(f.reshape(19,19,19),norm='forward').real
    def spec(f):return np.fft.fftn(f,norm='forward').ravel()
    def norm(x):return np.linalg.norm(x)
    def calc(z):
        N,R=maps(z)
        a,b=costs(z,N,R)
        full,x=fft(z)
        zz=spec(x*x)
        B=-(1+K)*z-spec(x**3)[loc]/6+.01*(2*spec(x*fft(K*z)[1])[loc]-K*zz[loc])
        J=-np.diag(1+K)-zz[diff]/2+.02*(K[None,:]+d2-K[:,None])*full[diff]
        T=vol-full[lookup]
        s=np.zeros(123,complex)
        P=np.zeros((123,123),complex)
        V=np.zeros((123,123),complex)
        for tri in tris:
            for r,c in enumerate([1,.84,-.61]):
                l,h,j=tri[r],tri[r-1],tri[r-2]
                s[l]+=c*z[h]*z[j]/24
                P[l,h]+=c*z[j]/24
                P[l,j]+=c*z[h]/24
                V[h,j]+=c*B[l]/24
                V[j,h]+=c*B[l]/24
        g=(J.T@s+P.T@B)[::-1]/np.sqrt(q)
        H=(V+P.T@J+J.T@P+np.einsum('i,ijk->jk',s[i],T))[::-1]/Q
        assert abs(H-H.conj().T).max()<1.e-12
        h=eigvalsh(H)
        A=full[diff]
        k2=1+K
        # M from multiplying ZW in full space including out-of-band modes.
        t=1/(4*(1/6-.005))
        M=np.diag(k2)+zz[diff]/2-.02*d2*A
        M-=t*(zz[diff]/4-.005*(K[None,:]+K[:,None])*A+.0001*np.diag(K*K))
        L=np.diag(k2-3*K*K/4400)-.02*d2*A
        z1=[norm(g-.05*R/np.sqrt(q)),norm(g),-h[0]/2,-h[-1],
            norm(a3@tensors.inputs(z)),f4(z),np.linalg.norm(N,2),*a,*b,
            eigvalsh(M/Q)[0],eigvalsh((M+.8*np.eye(123))/Q)[0],eigvalsh((L+np.eye(123))/Q)[0]]
        F=B+q*z
        G=(J+np.diag(q))/np.sqrt(q)
        D=np.sqrt((np.sum(abs(G)**2,1)+abs(np.sum(G*G[:,::-1],1)))/2)
        def lp(v,p):return np.mean(abs(v)**p)**(1/p)
        for sect in shells:z1.extend((lp(z[sect],8),lp(F[sect],8/3),lp(D[sect],8/3)))
        op=(J+np.diag(K+3))[i]
        V=op/np.sqrt(q)
        P=(T/Q).reshape(42,-1)
        z1.extend([norm(z),gram(zz[diff[i][:,i]]),gram(V@V.conj().T),
                   gram(P@P.conj().T),gram(op@op.conj().T)])
        return np.array(z1)
    error=np.max(abs(np.stack([calc(fields[j]) for j in subset])-rows[subset]),axis=0)
    result=dict(ids=subset.tolist(),per_column_max_abs=error.tolist(),max_abs=float(error.max()))
    print(json.dumps(result,indent=2),flush=True)
    assert error.max()<1.e-9

if __name__=='__main__':
    cap_cpus()
    work=Path(sys.argv[1]).resolve()
    assert (work/'complete.json').is_file()
    if '--compare' in sys.argv:
        compare(work)
    else:
        direct(work)
