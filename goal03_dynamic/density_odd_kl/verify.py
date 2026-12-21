"""Independent original-camera and Wick-pair checks on every nonlinear remainder group."""
from denominator import *
import numpy as np,zipfile,importlib.util
def source():
    fp=repo/'archive'/'TIRG_Phase03_Fixed_Drive_Closeout.zip'
    with zipfile.ZipFile(fp)as Z:
        ca=Z.read('src/direction_affine_field.py')
        sm=Z.read('src/posterior_smoothing.py')
        assert b'ix=(np.array([1,1,1]),np.array([0,1,2]),np.array([0,0,0]))'in sm
        assert b'eps=np.sqrt(var/2)*(rd.normal(size=Y.shape)+1j*rd.normal(size=Y.shape))'in ca
        assert b'var=.01*np.mean(abs(f[(slice(None),*ix)])**2,axis=0)'in ca
    # Access only the three public calibration variances, not the physical data.
    with np.load(repo/'out'/'steady'/'anchor.npz',allow_pickle=False)as Z:v=Z['var']
    assert len(v)==3
    assert all(0<F(float(x))<=F(t,grid)for x,t in zip(v[[0,2,1]],sensor))
    return dict(var=v.tolist(),smoothing=hashlib.sha256(sm).hexdigest(),capture=hashlib.sha256(ca).hexdigest())
def words():
    spec=importlib.util.spec_from_file_location('independent_edges',repo/'goal03_sigma'/'check'/'reference.py')
    ref=importlib.util.module_from_spec(spec);spec.loader.exec_module(ref)
    W=Counter()
    for (a,c,b,d),v in ref.algebra()[1].items():W[a,c,min(b,d),max(b,d)]+=v
    assert len(W)==108 and dict(W)==coef()
    sys.path.insert(0,str(base/'density_next'))
    import endpoint
    Y=Counter()
    for key,v in W.items():Y[tuple(t-min(key)for t in key)]+=v
    assert {k:v for k,v in Y.items()if v}==endpoint.weights()
    print('absolute, stationary words',len(W),len(endpoint.weights()))
    return W
def contraction(W):
    r,var=exposure()
    l=lcm(*(x.denominator for x in W.values()))
    parts=defaultdict(Counter)
    def reset(i,t):
        yield ((i,t),None,1)
        for j in range(1,t+1):yield None,14*i+9+j,r[i]**(t-j)*grid**(4-t+j)
    for t,v in W.items():
        for term in product(*(reset(i,t0)for i,t0 in zip((0,1,2,2),t))):
            P,A,w=zip(*term)
            diff=tuple(sorted(i for i in A if i is not None))
            free=tuple(i for i in P if i is not None)
            parts[diff][free]+=prod(w)*int(v*l)
    @cache
    def kernel(i,s,t):
        x,y,v=var[i]
        u=sum(r[i]**(s+t-2*j)*grid**(8-s-t+2*j)for j in range(1,min(s,t)+1))
        return y*u+int(s==t)*v*grid**8,x*r[i]**(s+t)*grid**(8-s-t)
    @cache
    def mode(i,left,right):
        assert len(left)==len(right)<=2
        if not left:return (1,)
        if len(left)==1:return kernel(i,left[0],right[0])
        row=[0]*3
        for seq in (right,right[::-1]):
            a,b=[kernel(i,s,t)for s,t in zip(left,seq)]
            for x,y in product((0,1),repeat=2):row[x+y]+=a[x]*b[y]
        return tuple(row)
    @cache
    def split(P):return tuple(tuple(t for j,t in P if j==i)for i in range(3))
    out={}
    for tag,raw in parts.items():
        rows=[(split(k),v)for k,v in raw.items()if v]
        acc=Counter()
        for j,(L,a)in enumerate(rows):
            for k,(R,b)in enumerate(rows[:j+1]):
                v=a*b*(1+(j!=k))
                modes=[mode(i,x,y)for i,(x,y)in enumerate(zip(L,R))]
                for e,n0 in enumerate(modes[0]):
                    for f,n1 in enumerate(modes[1]):
                        for g,n2 in enumerate(modes[2]):acc[e,f,g]+=v*n0*n1*n2
        den=l*l*grid**(len(tag)*8+(4-len(tag))*9)
        if any(acc.values()):out[tag]={k:F(v,den*moment(k))for k,v in acc.items()if v}
    return out
if __name__=='__main__':
    print(source())
    W=words()
    row=expand(W,exposure()[1],exposure()[0])
    by_pairs=contraction(W)
    assert by_pairs=={k:v[0]for k,v in row.items()}
    data=json.loads((folder/'checked.json').read_bytes())
    assert data==json.loads(json.dumps(run()))
    c=F(data['KL_per_micro_squared'])
    assert 0<c<=2*(h*h/F(10**6))**2/F(data['M2'])
    assert (h*h/F(10**6))**2/F(data['M2'])<1
    print('exact group agreement',len(by_pairs),'KL/micro^2',c)
