"""Shifted signed low-frequency inverse for the adjoint Galerkin residual (pilot)."""
from residual import *
from time import monotonic
from hashlib import sha256
from scipy.linalg.lapack import dposv
def read(key):return json.loads((base.parent/(key+'.json')).read_bytes())
b=43.27802432937124
eta=.632310375
k=b/144
ell=1-eta-k
alphas=np.array([0.,.01,.03,.05,.08,.1,.14,.18,ell/k])
def rawnegative(api,a,raw,keys,Lam,R):
    h={}
    for d in (6,7,8):
        s=np.zeros(73)
        for left in ({6:[2,3],7:[3],8:[4]}[d]):
            tmp=np.zeros_like(s)
            x=stream(api,a,raw,d,left)
            api.histogram(ct.c_void_p(tmp.ctypes.data))
            assert abs(tmp.sum()-x['square'])<1e-8
            s+=tmp
        for i,y in enumerate(s):
            if y:h[d,i]=y
    for H,x in zip(keys,R):
        if H:
            t=(len(H),(c.rate(H)-1487*len(H))//4500)
            h[t]=h.get(t,0.)+x*x
    neg=[x/(d*2.974+9*i-144)for (d,i),x in h.items()if d*2.974+9*i<144]
    pos=[(d*2.974+9*i,x)for (d,i),x in h.items()if d*2.974+9*i>144]
    return h,sum(neg),np.array([sum(y/((1+alpha)*lam-144)for lam,y in pos)for alpha in alphas])
def rhs(api,keys,g,R,space):
    vs=np.zeros((7959,len(alphas)),dtype='d')
    stats=np.zeros(9,dtype='d')
    q=ct.c_void_p;i=ct.c_int
    api.config.argtypes=[q,i,q,q,q]
    api.band.argtypes=[i,q,i,q,ct.c_double,q,q]
    g1=np.zeros_like(R);g1[:848]=g
    def pack(H):
        return bytes([H.count(61)])+bytes(i+1 for i in H if i!=61)
    meta=read('density_high/checked')['source']
    assert meta==json.loads((space/'head.json').read_bytes())
    assert len(R)==len(keys)
    assert api.config(b''.join(t[:123]for t in c.trans),len(keys),b''.join(pack(H).ljust(8,b'\0')for H in keys),R.ctypes.data,g1.ctypes.data)==0
    n=0
    for j in range(128):
        x=(space/('p'+str(j))).read_bytes()
        assert len(x)%32==0
        n+=len(x)//32
        code=api.band(len(x)//32,x,len(alphas),alphas.ctypes.data,k,vs.ctypes.data,stats.ctypes.data)
        assert code==0,code
    assert n==meta['entries']
    return vs,stats
def response(v,space):
    n=len(v)
    M=np.memmap(space/'mat',dtype='<i8',mode='r',shape=(n,n))
    assert sha256(M).hexdigest()==read('density_high/exact')['matrix_sha256']
    A=np.empty(M.shape,dtype='d',order='F')
    for i in range(0,n,80):A[i:i+80,:]=M[i:i+80,:]
    del M
    A/=2**40
    chol,y,info=dposv(A,v,lower=1,overwrite_a=1,overwrite_b=0)
    assert info==0
    return (v*y).sum(axis=0),y
def evaluate(space):
    keys,W,rates,B=load()
    stat,a,g,R=low(keys,W,rates,B)
    with native('support.c')as api:
        raw=init(api,a)
        h,neg,pos=rawnegative(api,a,raw,keys,rates,R)
        v,st=rhs(api,keys,g,R,space)
    print('n',st,'raw',neg,pos,'linear',np.linalg.norm(v,axis=0),flush=True,file=sys.stderr)
    inverse,y=response(v,space)
    out=[]
    for i,alpha in enumerate(alphas):
        t=pos[i]+neg+inverse[i]
        val=dict(alpha=float(alpha),positive=pos[i],negative=neg,inverse=inverse[i],sum=t,tail=t/(4*k*ell))
        if alpha<ell/k-1e-12:val['error']=t/(4*k*(ell-k*alpha))
        out.append(val)
    return dict(k=k,ell=ell,rows=out,seen=st.tolist())
if __name__=='__main__':
    d=evaluate(Path(sys.argv[1]))
    print(json.dumps(d,indent=1))
    if '--store'in sys.argv:
        with (base/'probe.json').open('x',encoding='ascii')as f:json.dump(d,f,indent=1);f.write('\n')
    else:
        ref=read('density_adjoint4/probe')
        for a,b0 in zip(d['rows'],ref['rows']):
            assert abs(a['sum']-b0['sum'])<1e-8
