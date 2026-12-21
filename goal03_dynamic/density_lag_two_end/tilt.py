"""Positive generating functions for post-D4 multiplicities, all m=7,8 inputs."""
from signed import *
from angular2 import angular as oldcompiler,stream as oldstream
import inspect
inc=.025
def fresh():
    # Mark the fourth drift output legs. Old slots will be charged in full.
    table=np.zeros((123,32768,8))
    for (P,R),v in f.vertices().items():
        hook=(len(P),len(R))
        if hook not in hooks:continue
        def pm(x):return factorial(len(x))//prod(factorial(b)for b in Counter(x).values())
        p=16384+sum(f.ix[j]@[1,32,1024] for j in P)
        for k in R:table[k,p,hooks.index(hook)]+=v*v/(pm(P)*pm(R))
    np.testing.assert_allclose(table.sum(0),forces()*np.array([b for a,b in hooks]),atol=1e-14,rtol=1e-12)
    return table
def patch():
    # Reuse the checked moment marginal table. Only the two indicated weights change.
    c=inspect.getsource(oldcompiler).replace('def angular():','def build():')
    c=c.replace('src.write_bytes(','''src.write_bytes(("#define INC "+str(inc)+"\\nstatic int mark;\\n"+''').replace('kernel).encode())',"""kernel))
                 .replace('return formAngles(phi,r,out);','''mark=(int)iv[123]; cov[mark]*=1.+INC;
                      int ret=formAngles(phi,r,out); cov[mark]=iv[mark]; return ret;''')
                 .replace('tally(F,l,3','for(int y=0;y<l;y++)if(F[y]==mark)c*=1.+INC; tally(F,l,3').encode())""")
    s=inspect.getsource(oldstream).replace('def stream(api,E,A):','def ray(api,E,A,i,Q):')
    s=s.replace('assert not api.start','cf=np.r_[iv,i];phi=forces()+inc*Q[i]\n    assert not api.start')
    s=s.replace('iv.ctypes.data,forces().ctypes.data','cf.ctypes.data,phi.ctypes.data')
    s=s.replace('hi=forces().max','hi=phi.max')
    lib=globals().copy()
    exec(c+'\n'+s,lib)
    return lib['build'],lib['ray']
def raw(A,b,i,dest,E,api,streamfn,Q):
    path=dest/('mark'+str(i)+'_'+paircode(E,A)+'.npz')
    with np.load(dest/('angles_'+paircode(E,A)+'.npz'))as z:G,L,labels=z['G'],z['L'],z['labels']
    if not path.exists():
        T,Y,keys=streamfn(api,E,A,i,Q)
        np.testing.assert_array_equal(keys,labels)
        np.testing.assert_allclose(Y,L,rtol=1.e-9,atol=1.e-15)
        M=(T-G)/inc
        with path.open('xb')as v:np.savez(v,M=M)
    else:M=np.load(path)['M']
    return metric(A,M,L),labels
def charge(W):
    op=np.array(read('rough')['matrix'])
    hi=forces().max(axis=0)
    vals=np.zeros((11,W.shape[-1]))
    for t,(m,_)in enumerate(branches):
        left=op[:11,m].copy()
        for j,(a,b)in enumerate(hooks[:-1]):
            n=m-a+b
            scale=factorial(n)*factorial(m)/factorial(m-a)**2
            vals[n]+=sqrt(scale)*W[t,j]
            left[n]-=sqrt(scale*hi[j])
        assert min(left)>-1.e-9
        vals+=np.maximum(0.,left[:,None])*W[t,-1]
    return vals
def run(dest):
    Q=fresh()
    build,ray=patch()
    out={}
    with build() as api:
        for A in groups():
            if len(A)!=2:continue
            for b in sorted(set(A)):
                rows=[]
                for i in (idx[b],122-idx[b]):
                    val=0.
                    for E in family(A):
                        W,labels=raw(A,b,i,dest,E,api,ray,Q)
                        val+=charge(W)
                    print(code(A),i,float(np.linalg.norm(val)),file=sys.stderr,flush=True)
                    rows.append(val)
                now=np.asarray(rows)
                ref=np.asarray(read('angular2')['parts'][code(A)]['orders'])
                assert (now<=np.sqrt(11*(1+inc)**11)*ref+1e-8).all()
                for j,t in enumerate(labels):
                    if key(t)[1][0][0]==b:out[str(t)]=now[:,:,10*j:10*j+10].tolist()
    assert len(out)==33
    return out
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),separators=(',',':')))
