from solve import *
from scipy.sparse import bmat
def indexer(y):
 ix=np.argsort(y)
 def lookup(x):
    t=ix[np.minimum(y[ix].searchsorted(x),len(ix)-1)]
    return np.where(y[t]==x,t,-1)
 return lookup
extra=np.fromfile('extra','u8')
ps=indexer(hi['f0'])(extra)
assert (ps>=0).all()
k=len(extra)
N=n+k
keys=np.r_[lo['f0'],extra]
ex=indexer(keys)
fromhi=np.full(m,-1,dtype='i4')
fromhi[ps]=np.arange(k)
H=np.memmap('H',dtype='i4,i4,i4',mode='r')
ll=csc_matrix((k,n))
for i in range(0,len(H),1000000):
    y=H[i:i+1000000];idx=fromhi[y['f0']]
    a=(idx>=0)&(y['f1']>=0)
    ll+=csc_matrix((y['f2'][a]/1500,(idx[a],y['f1'][a])),shape=(k,n))
L2=np.fromfile('EL','u8,i8,i4,i4')
ix=ex(L2['f0']);a=ix>=0
rr=csc_matrix((L2['f1'][a].astype(float)/3e14,(ix[a],L2['f2'][a])),shape=(N,k))
wl=np.r_[wl,ww[ps]];lam=np.r_[lam,hlam[ps]];eo=np.r_[eo,np.where(extra>=2**42,-1,1)]
l=bmat([[l[:,:n],rr[:n]],[ll,rr[n:]]],format='csc')
A=(l+diags(eo.astype(float))@l@diags(eo.astype(float)))*.5;A.eliminate_zeros()
B=l-A;B.eliminate_zeros()
t=lam[1:]**-.5
R=diags(t*wl[1:]);E=diags(t/wl[1:]);M=-R@A[1:,1:]@E
def inv(p):
    u,info=gmres(M,R@p[1:],rtol=1e-13);assert not info
    return np.r_[0,E@u]
def trial(key):
    a,b=load(key)
    return np.r_[a,b[ps]]
u=inv(trial("anchor"))
direct=trial("direct") if os.path.exists("direct") else np.zeros(N)
v=inv(B@u+direct)
s=np.r_[np.load('trial.npz')['s'],np.zeros(k)]
print('trial',float((B@u+direct+A@v)[0]))
u[eo>0]=0;v[eo<0]=0
np.stack([s,u,v],axis=1).tofile("coef")
