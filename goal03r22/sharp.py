"""Three shell joint operator bounds. Static nodes only, same order as nodes.py."""
from pathlib import Path
import os, sys, time
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'goal03r21'))
from priceshift import h,A,q,k,np,gsample
u=h.u
leg=u[A]
assert np.array_equal(leg,-leg[::-1])
rows=np.arange(len(A))
w=sum((k[A]==r)*c/n for r,c,n in zip((9,18,45),(.00105006,.00125120,.00355730),(6,12,24)))/.00585856
assert abs(w.sum()-1)<1e-14
index=np.full(13**3,len(k),int)
index[h.contact]=np.arange(len(k))
shift=index[h.diff[A]]
delta=h.diff[A][:,A]
power=8/3

# Group the whitened Hessian columns (p,l) by their sum.
total,ids=np.unique(h.pair,return_inverse=True)
pairs=np.array(np.unravel_index(total,(13,13,13))).T-6
offset=leg[:,None,:]-pairs[None,:,:]
lookup=index[h.code(np.clip(offset,-6,6))]
cost=np.outer(1/q,1/q).ravel()
v=h.quad[:,::-1].ravel()
def sums(x):
    return np.bincount(ids,x,minlength=len(total))
weight=sums(cost)
cross=sums(cost*v)[np.searchsorted(total,h.contact[A])]
diag=sums(cost*v*v)[np.searchsorted(total,h.contact[A])]
assert (np.abs(leg[:,None,:]-pairs[None,:,:]).max()<=6 or
        np.all(lookup[(np.abs(leg[:,None,:]-pairs[None,:,:])>6).any(-1)]==len(k)))

# Contract opposite momentum columns together, exploiting real input.
ii,jj=np.triu_indices(123)
def pairid(a,b):
    lo=np.minimum(a,b)
    return lo*(245-lo)//2+np.maximum(a,b)
assert np.array_equal(pairid(ii,jj),np.arange(len(ii)))
square=h.csr_matrix(((1+(ii!=jj).astype(float)).astype(complex),
                     (h.pair[123*ii+jj],np.arange(len(ii)))),shape=(13**3,len(ii)))
rr,ss,tt=np.nonzero((lookup[:21,None,:]<123)&(lookup[None,:,:]<123))
prod=h.csr_matrix((weight[tt].astype(complex),(rr*42+ss,
                  pairid(lookup[rr,tt],122-lookup[ss,tt]))),shape=(21*42,len(ii)))

def bound(B):
    # For real inputs |y_i|^2 <= (B_ii+|B_i,-i|)/2 on the unit ball.
    lim=(B[:,rows,rows].real+abs(B[:,rows,rows[::-1]]))*.5
    fac=np.sqrt(w*np.maximum(0.,lim)**(1/3))
    M=np.ascontiguousarray(fac[:,:,None]*B*fac[:,None,:])
    for _ in range(3):
        M=M@M
    return abs(M).sum(-1).max(-1)**(1/(8*power))

def compute(z,check=False):
    pad=np.zeros((len(z),124),complex)
    pad[:,:123]=z
    a=np.ascontiguousarray(z.T)
    pair=a[ii]*a[jj]
    zz=(square@pair).T
    C=zz[:,delta]
    G=np.ascontiguousarray(-.5*zz[:,h.diff[A]]+pad[:,shift]*h.grad[A])
    G[:,rows,A]+=2
    G/=np.sqrt(q)
    B=G@G.conj().transpose(0,2,1)
    # For T_i,p,l = (v_p,l 1_{p+l=i} - z_{i-p-l})/sqrt(q_p q_l),
    # the grouped Hessian Gram is the sum below plus two cross terms.
    H=np.empty_like(B)
    H[:,:21,:]=(prod@pair).reshape(21,42,len(z)).transpose(2,0,1)
    H[:,21:,:]=H[:,20::-1,::-1].conj()
    H[:,rows,rows]+=diag
    H-=pad[:,shift[:,A]]*(cross[None,:]+cross[:,None])
    if check:
        for j,x in enumerate(z):
            T=pad[j,lookup[:,ids]]
            T=(v*(h.contact[A,None]==h.pair)-T)*np.sqrt(cost)
            np.testing.assert_allclose(H[j],T@T.conj().T,atol=1e-12)
            from mixed import jac,physical,spec
            ref=(jac(x)[A]+np.eye(123)[A]*(k[A,None]+3))/np.sqrt(q)
            np.testing.assert_allclose(G[j],ref,atol=1e-12)
            from mixed import D
            np.testing.assert_allclose(C[j],spec(physical(x)**2)[D[A][:,A]],atol=1e-12)
        for gram in (C,B,H):
            peak=(gram[:,rows,rows].real+abs(gram[:,rows,rows[::-1]]))*.5
            root=np.sqrt(w*peak**(1/3))
            exact=np.linalg.eigvalsh(root[:,None,:]*gram*root[:,:,None])[:,-1]**(1/power)
            assert np.all(exact<=bound(gram)+1e-12)
    return np.column_stack([bound(g) for g in (C,B,H)])

def sample(rng,batch):
    z=rng.standard_normal((batch,123))
    z[:,61]*=np.sqrt(2.)
    a=z[:,:61]+1j*z[:,62:]
    return np.column_stack([a,z[:,61],a[:,::-1].conj()])/np.sqrt(2*q)+h.center

def uniform():
    # Check the displacement estimate with rational arithmetic.
    from fractions import Fraction as F
    from collections import defaultdict
    col=defaultdict(F)
    for i in A:
        c,n={9:(105006,6),18:(125120,12),45:(355730,24)}[int(k[i])]
        for j in range(len(q)):
            col[tuple(u[i]-u[j])]+=F(c,585856*n)/F(int(k[j])*1000+2974,1000)
    top=max(col.values())
    assert top**3/F('2.974')<F('.258')**8
    assert sum(F(1000,1000*int(x)+2974)**2 for x in k)<F('.469')**2
    print('uniform shift',float(top),float(top**3/F('2.974'))**.125)

def run(test=False,verify=False):
    uniform()
    seed=int((home/'seed.txt').read_text('ascii').strip(),16)
    start=time.perf_counter()
    count=4 if verify else (2 if test else 352)
    out=np.empty((count*512,3))
    folder=Path(os.getenv('TEMP','/tmp'))/('tirg22_'+str(seed)[:18])
    verified=0
    print('ready',flush=True)
    for j in range(count):
        key=np.random.SeedSequence(seed,spawn_key=(j,))
        z=sample(np.random.default_rng(key),512)
        if j==0:
            rng=np.random.default_rng(key)
            np.testing.assert_array_equal(z,np.stack([gsample(rng) for _ in range(512)]))
            compute(z[:4],True)
            print('verified',time.perf_counter()-start,flush=True)
        temp=folder/f'{j:04}.npy'
        if temp.exists():
            np.testing.assert_allclose(np.linalg.norm(z,axis=1),np.load(temp)[:,28],rtol=1e-12)
            verified+=1
        for i in range(0,512,64):
            a=512*j+i
            out[a:a+64]=compute(z[i:i+64],verify)
        if j==1 or j%32==31:
            print(j+1,time.perf_counter()-start,out[:512*(j+1)].mean(0),flush=True)
    print('min mean max',out.min(0),out.mean(0),out.max(0),'temp checks',verified,flush=True)
    assert np.isfinite(out).all() and np.all(out>0)
    if verify:
        dst=home/'sharp.npy'
        if dst.exists():
            np.testing.assert_allclose(out,np.load(dst)[:len(out)],rtol=1.e-10)
    elif not test:
        dst=home/'sharp.npy'
        if dst.exists():
            np.testing.assert_allclose(out,np.load(dst),rtol=1.e-10)
        else:
            np.save(dst,out)
if __name__=='__main__':
    run('--test' in sys.argv,'--verify' in sys.argv)
