"""Compare selected graph columns and high rows to explicitly oriented products."""
import sys,os,ctypes as ct,tempfile,math
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from expand import *
sys.path.insert(0,str(source))
import graph as ref
import gc
from contextlib import contextmanager
@contextmanager
def probe():
    # Source in our directory, build products confined to a fresh temp dir.
    original=ref.project
    try:
        ref.project=here
        with ref.library('probe')as lib:
            ref.project=original
            yield lib
    finally:
        ref.project=original
def tol(test,v,err,tag):
    assert abs(test-v)<=err*(1+abs(v)),(tag,test,v)
def audit_inputs():
    assert ref.c.S.bias==bias and ref.c.S.lin==linear
    assert list(ref.c.q)==[int(500*q)for q in Q]
    assert ref.I==Q4
    assert all(ref.c.id0[x]==i for i,x in enumerate(V))
    assert set(g[:123]for g in G)==set(t[:123]for t in ref.c.trans)
    M=column(Q4,6)
    assert M=={h:F(x,ref.c.B)for h,x in ref.c.column(least(Q4)).items()if x}
    for i in range(4):
        A=column(Q4,6,[i])
        assert A=={h:F(x,ref.c.B)for h,x in ref.endpoint(i).items()if x}
    out=[]
    for x,y in zip(intrinsic(),ref.sources()):
        for H in set(x)|set(y):tol(y.get(H,0.),float(x.get(H,0)),1e-14,H)
        out.append(sum(v!=0 for v in x.values()))
    return out
def choose(M):
    L=set()
    for n in range(1,7):
        L.add(bytes([Z])*n)
        rows=[h for h in M.words if len(h)==n]
        L.add(rows[0]);L.add(rows[len(rows)*37//89]);L.add(rows[-1])
    L.update(map(least,[Q4,Q4+bytes([Z]),Q4+bytes([Z,Z]),
             toword([a,neg(a)]*3),toword([a,a,a,(-3,0,0),(0,0,0),(0,0,0)]),
             toword([a,b,c,neg(a),neg(b),neg(c)]),toword([a,a,neg(a),neg(a),b,neg(b)])]))
    return sorted(L,key=lambda h:(len(h),h))
def columns(M):
    cols=choose(M)
    stats=Counter()
    L=np.arange(M.n,dtype='i8')
    y=(L%37-18).astype('d')/19
    b=M.transpose(y,.625)
    for H in cols:
        i=M.index[H]
        tol(M.w[i],math.sqrt(mass(H)),1.e-14,H)
        tol(M.q[i],float(sum(Q[j]for j in H)),1.e-14,H)
        assert M.o[i]==len(orbit(H))
        X=np.zeros(M.n)
        X[i]=1.
        mu,C=M.apply(X)
        exact=column(H,6)
        tol(mu,float(exact.get(b'',0)),1.e-11,H)
        v=M.vec(exact)
        np.testing.assert_allclose(C,v,rtol=2e-12,atol=2e-11)
        tol(b[i],float(v@y)+mu*.625,1e-10,H)
        for h,w in exact.items():
            if w:stats[len(H),len(h)]+=1
    assert set(k for j,k in stats if j==6)=={2,3,4,5,6}
    return dict(inputs=[h.hex()for h in cols],nonzero={str(k):v for k,v in sorted(stats.items())})
def rows(M,solution,n):
    low=low_words(n)
    X=sorted(set(low)|set(extra(n)))
    tab=json.loads((source/f'rank{n}.json').read_bytes())
    P=ct.c_void_p
    a=M.a
    a.startjoin.argtypes=[P,ct.c_char_p]
    a.witness.argtypes=[ct.c_int,ct.c_int]+[P]*3
    B=np.zeros((len(X),9*n+1,6,6))
    empty=np.zeros(M.n)
    with tempfile.TemporaryDirectory(prefix='tirg-phase-audit-')as d:
        f=Path(d)/'slice'
        assert a.startjoin(empty.ctypes.data,os.fsencode(f))==0
        assert a.witness(n,len(X),b''.join(X),solution.ctypes.data,B.ctypes.data)==0
        assert a.endjoin()==0
        rec=f.read_bytes()
    assert len(rec)==len(X)*72
    Y=np.frombuffer(rec,'<f8').reshape(-1,9)[:,3:]
    tables=Counter()
    inv=Counter()
    for j,H in enumerate(X):
        assert rec[72*j:72*j+n]==H
        lam=sum(Q[i]for i in H)
        assert int.from_bytes(rec[72*j+8:72*j+12],'little')==lam*500
        assert rec[72*j+12]==len(orbit(H))
        bin0=sum(E[i]for i in H)
        scale=math.sqrt(float(mass(H)/lam))*len(orbit(H))
        z=np.zeros(6)
        for C,k in high_columns(H).items():
            z+=float(k)*solution[M.index[C]]
            tables[len(C),len(H)]+=1
        z*=scale
        np.testing.assert_allclose(z,Y[j],rtol=3e-11,atol=1e-13)
        B0=np.zeros_like(B[j])
        B0[bin0]=np.tril(np.outer(z,z))
        np.testing.assert_allclose(B0,B[j],rtol=5e-11,atol=1e-14)
        if H in low:inv[bin0]+=1
    W=B.sum(axis=0)[:9]
    W+=np.tril(W,-1).transpose(0,2,1)
    np.testing.assert_allclose(W,np.array(tab['layers'][:9]),rtol=2e-11,atol=1e-13)
    return dict(rows=len(X),whole_bands={str(k):w for k,w in sorted(inv.items())},
                branches={str(k):w for k,w in sorted(tables.items())},
                high=[h.hex()for h in X if h not in low])
def run(path):
    counts=json.loads((here/'counts.json').read_bytes())
    endpoint=audit_inputs()
    print('phase',endpoint,flush=True)
    least.cache_clear();gc.collect()
    with probe()as lib:
        M=ref.Graph(lib)
        assert all(sum(len(h)==n for h in M.words)==counts['orbit'][n]for n in range(1,7))
        assert all(round(sum(o for h,o in zip(M.words,M.o)if len(h)==n))==counts['oriented'][n]for n in range(1,7))
        reverse=columns(M)
        print('columns',len(reverse['inputs']),flush=True)
        with np.load(path/'solution.npz')as fp:
            assert fp.files==['a','c','ad','ac','dc','ae']
            solution=np.ascontiguousarray(np.stack([fp[k]for k in fp.files],axis=1),dtype='d')
        assert solution.shape==(M.n,6)
        high={str(n):rows(M,solution,n)for n in (7,8)}
        print('trace',[v['rows']for v in high.values()],flush=True)
    return dict(phase=endpoint,columns=reverse,trace=high)
if __name__=='__main__':
    z=run(Path(sys.argv[1]))
    f=here/'checked.json'
    if '--store'in sys.argv:
        with f.open('x')as w:json.dump(z,w,indent=1);w.write('\n')
    else:assert json.loads(f.read_bytes())==z
