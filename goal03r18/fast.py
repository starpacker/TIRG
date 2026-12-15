"""Static Gibbs reweighting of Gaussian inputs on the original 123 modes."""
import numpy as np
from scipy.sparse import csr_matrix
import local

mass = 2.
k, u = local.k, local.wave
q = k+mass
abc = local.abc
v = np.array([1.,.84,-.61])
assert (k[abc] == [9,18,45]).all()

def code(x):
    return (x+6)@np.array([169,13,1])
def prep():
    a, b = np.triu_indices(123)
    m, inv = np.unique(code(u[a]+u[b]),return_inverse=True)
    keep = inv <= len(m)//2
    a,b,inv = a[keep], b[keep], inv[keep]
    pair = np.where(a==b,1.,2.)
    contact = m.searchsorted(code(u))
    active = .01*(k[a]+k[b])
    col = np.arange(len(a))
    mat = csr_matrix((pair.astype(complex),(inv,col)),shape=(1+len(m)//2,len(col)))
    labels = np.unique(abc[abc<61])
    f = (mat[contact[labels],:].multiply(active[None,:])-mat[contact[labels],:].multiply(k[labels,None]*.01)).tocsr()
    diff = m.searchsorted(code(u[labels,None]-u[None,:]))
    assert np.array_equal(m[diff],code(u[labels,None]-u[None,:]))
    return a,b,labels,mat,f,diff

a,b,labels,mat,f,diff = prep()

# Keep only the real part, so conjugate partners have equal contributions.
half = abc[:,0]<61
tri = abc[half]
ii = np.minimum(tri,122-tri)
conj = tri>61
pos = np.searchsorted(labels,ii)
assert np.array_equal(labels[pos],ii) and len(tri)*2==len(abc)

def evaluate(x):
    # shape 123 x batch, static Fourier values with conjugate symmetry
    xy = x[a]*x[b]
    y2 = mat@xy
    S = np.einsum('ij,ij->j',x,x[::-1]).real
    U = 2*np.einsum('ij,ij->j',y2,y2.conj()).real-y2[-1].real**2
    y2 = np.vstack((y2, y2[-2::-1].conj()))
    w = np.exp(.5*(mass-1)*S-U/24)
    passive = -(k[labels,None]+1)*x[labels]-np.einsum('ij,kij->kj',x,y2[diff])/6
    active = f@xy
    z=x[tri]
    pair = v[None,:,None]*(np.roll(z,1,axis=1)*np.roll(z,-1,axis=1))
    def project(t):
        value = t[pos]
        return (np.where(conj[:,:,None],value.conj(),value)*pair).real.sum((0,1))/len(tri)
    return np.column_stack((w,project(passive),project(active)))

def sample(rng,m):
    z=rng.normal(size=(m,123))
    z[:,61]*=np.sqrt(2)
    x=np.column_stack((z[:,:61]+1j*z[:,62:],z[:,61],z[:,:61][:,::-1]-1j*z[:,62:][:,::-1]))/np.sqrt(2*q)
    return evaluate(x.T.copy())

if __name__=='__main__':
    from time import perf_counter
    local.q=q
    seed=87218900
    r=local.sample(np.random.default_rng(seed),128)
    y=np.column_stack([r[:,0],r[:,1:4]@v,r[:,4:7]@v])
    check=sample(np.random.default_rng(seed),128)
    print('absolute max |fast-local|',abs(check-y).max(0))
    np.testing.assert_allclose(check,y,atol=1.e-13,rtol=1.e-13)
    gen=np.random.default_rng(seed+1)
    for size in (4,8,16,32,64,128,256):
        t=perf_counter()
        for _ in range(2048//size):sample(gen,size)
        print(size,(perf_counter()-t)/2048*1.e6,'us/sample',flush=True)
