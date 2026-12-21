"""Exact replay of stationary polynomial controls against six signed components."""
from solve import *
from fractions import Fraction as F
from math import isqrt
from functools import cache
import control as old
from scipy.sparse import csc_matrix,vstack
from scipy.linalg import solve as chol

Z=10**22
Y=10**35
grid=10**15
Q=[1487+4500*sum(i*i for i in k)for k in M.K]
def load(name):
    return json.loads((base.parent/(name+'.json')).read_bytes())
def read_bin(k):return gzip.decompress((base/(k+'.gz')).read_bytes())
def stored():
    raw=read_bin('orbit')
    n=len(raw)//7
    assert n==165966 and len(raw)==7*n
    return np.frombuffer(raw[:6*n],np.uint8).reshape((n,6)),np.frombuffer(raw[6*n:],np.uint8)

def gen6(keys):
    labels,mass=stored()
    with module('lift.c')as lib:
        h,m,g=setup(lib)
        assert np.array_equal(h,labels)and np.array_equal(m,mass)
        f=[w for w in keys if len(w)==4]
        assert keys[-len(f):]==f
        ptr=np.zeros(len(keys)+1,np.int32)
        r=np.empty(4000000,np.int32);a=np.empty_like(r)
        lib.lift.argtypes=[ct.c_int]+[ct.c_void_p]*4
        n=lib.lift(len(f),b''.join(f),ptr[-len(f)-1:].ctypes.data,r.ctypes.data,a.ctypes.data)
        assert n==int(ptr[-1])and 0<n<=len(a)
        G=csc_matrix((a[:n],r[:n],ptr),shape=(len(mass),len(keys)),dtype=np.int64)
    return G
def lbase():
    raw=gzip.decompress((base.parent/'density_patch/operator.gz').read_bytes())
    n,=struct.unpack_from('<Q',raw)
    den,H,C=json.loads(raw[8:8+n])
    keys=[bytes.fromhex(h)for h in H];assert keys[0]==b''
    idx=next(i for i,h in enumerate(keys)if len(h)>4)
    assert idx==848
    ptr=np.frombuffer(raw,'<u4',len(H),8+n)
    off=8+n+4*len(H)
    inds=np.frombuffer(raw,'<u2',int(ptr[idx-1]),off)
    codes=np.frombuffer(raw,'<u4',int(ptr[idx-1]),off+2*int(ptr[-1]))
    return keys,den,C,ptr[:idx],inds,codes
def source(cam,tag):
    low=old.inputs(cam,tag,5)
    labels,count=stored()
    i=int(tag=='minus')
    y=np.frombuffer(read_bin(cam),np.uint64).reshape((2,len(count),4))
    base_coeff={}
    for h,w,x,e in low:
        m=x*Z;t=e*Z
        assert m.denominator==t.denominator==1
        base_coeff[h]=int(m),int(t)
    tail=[]
    for t in y[i]:
        x,e=pair(t.tobytes())
        tail.append((x*(4*Z//(S*S)),e*(4*Z//(S*S))))
    assert 4*Z%(S*S)==0
    return base_coeff,tail
class Solver:
    def __init__(self):
        self.low=lbase()
        keys,den,C,ptr,I,J=self.low
        self.columns=keys[1:848]
        self.G=gen6(self.columns)
        print('Generator entries through five',len(I),'six',self.G.nnz,flush=True)
        self.bound=int(self.G.sum(axis=1).max())
        samples={h:w for h,w,_,_ in old.inputs('A','plus',5)}
        assert len(keys)==len(samples)+1
        self.rows=keys[1:]
        labs,counts=stored()
        self.rows+=list(map(bytes,labs))
        # 48 times squared mass for a unit amplitude in the whitened orbit average.
        self.weights=[int(48*samples[h])for h in keys[1:]]
        assert all((48*samples[h]).denominator==1 for h in keys[1:])
        self.weights+=[48//int(m)*M.fact(bytes(h))for m,h in zip(counts,labs)]
        self.white=[isqrt(Y*Y*500**len(h)//prod(Q[j]for j in h))for h in self.rows]
        self.fit_table=None
    def vector(self,cam,tag):
        a,b=source(cam,tag)
        return [a[h]for h in self.low[0][1:]]+b
    def proposal(self,cam,tag,data,high):
        if (base/'trial.json').exists():
            z=load('density_hist_six/trial')
            assert z['keys']==[h.hex()for h in self.columns]
            return z[cam][tag]
        keys,den,C,ptr,I,J=self.low
        if self.fit_table is None:
            mat=csc_matrix((np.array([v/den for v in C])[J],I,ptr),shape=(len(keys),len(self.columns)))
            w=np.sqrt(np.array(self.weights)/48)
            K=vstack([mat[1:],self.G*(-1./6)],format='csc')
            K=K.multiply((w*np.array([y/Y for y in self.white]))[:,None]).tocsc()
            m=mat[0].toarray()[0]
            R=(K.T@K).toarray()
            e=chol(R,m,assume_a='pos')
            self.fit_table=K,w,m,R,e
        K,w,m,R,e=self.fit_table
        y=w*np.array([x/Z for x,r in data])
        a=chol(R,-(K.T@y),assume_a='pos')
        a-=e*((float(high)+np.linalg.norm(y+K@a)**2)/(float(old.sigma)**2-m@e))**.5
        return [round(float(v)*grid)for v in a]
    def apply(self,trial):
        keys,den,C,ptr,I,J=self.low
        assert len(trial)==len(self.columns)
        raw=[0]*len(keys)
        for x,l,r in zip(trial,ptr,ptr[1:]):
            assert type(x)is int
            for i,j in zip(I[l:r],J[l:r]):raw[i]+=x*C[j]
        split=1<<25
        n=max(map(abs,trial))
        assert max(n//split+1,split)*max(1,self.bound)<2**63
        a=self.G@np.array([t//split for t in trial],dtype=np.int64)
        b=self.G@np.array([t%split for t in trial],dtype=np.int64)
        coeff=raw[1:]+[-split*i-j for i,j in zip(a.tolist(),b.tolist())]
        assert len(coeff)==len(self.rows)
        y=[]
        for i,(v,k)in enumerate(zip(coeff,self.white)):
            b=grid*(den if i<len(keys)-1 else 6)
            assert abs(v)*Z<=b*Y
            y.append(v*k*Z//(b*Y))
        return F(raw[0],den*grid),y
    def cert(self,data,trial,high):
        shift,added=self.apply(trial)
        bins=[[0]*17 for i in range(7)]
        norm=0
        for (x,t),c,w,h in zip(data,added,self.weights,self.rows):
            n=len(h)
            norm+=w*(abs(c)+2)**2
            for j in range(17):
                bins[n][j]+=w*(abs(x*16+j*c)+16*t+2*j)**2
        n2=F(norm,48*Z*Z)
        out=[]
        for i in range(17):
            t=F(i,16)
            w={d:F(bins[d][i],48*Z*Z*256)for d in range(1,7)}
            out.append((t,t*shift,high+sum(w.values()),n2*t*t,w))
        return out
    def fit(self,cam,tag):
        data=self.vector(cam,tag)
        cols=load('density_hist_energy/rotated')[cam][tag]['by_degree']
        high=16*sum(map(F,cols[7:]))
        trial=self.proposal(cam,tag,data,high)
        vals=self.cert(data,trial,high)
        prev=load('density_hist_control/five_checked')[cam][tag]
        assert [old.out(x)for x in list(vals[0][4].values())[:5]]==prev['raw']
        assert vals[0][4][6]<16*F(cols[6])
        state=dict(high=str(high),values=[[str(a),str(b),str(v),str(s)]for a,b,v,s,w in vals])
        return trial,vals,state

def price(cam,tag,lam=None,info=None,k=8,state=None):
    if state is None:state=load('density_hist_six/curve')[cam][tag]
    row=load('density_hist_hs/moments')[cam][tag]
    prior=load('density_hist_energy/checked')[cam]['P'if tag=='plus'else'N']
    b=F(row['fourth'])
    lam=F(prior['lam'])if lam is None else F(lam)
    info=F(prior['entropy'])if info is None else F(info)
    assert k>=8 and lam>0 and info>=0
    x=F(row['second_lower'])-b/(4*k**2)
    assert x>0
    z=max(F(),x*x/(1+(b+F(row['trace']))/lam)-F(row['matrix']))
    vals=[list(map(F,line))for line in state['values']]
    h,p=min((b+g+old.sigma*old.root(v),t) for t,g,v,lc in vals)
    best,q=min((old.matrix(b,v,g,lc,lam,info,z),t)for t,g,v,lc in vals)
    return dict(actual_fourth=old.out(h),actual_norm4sq=old.out(old.root(h)),
        matrix_rms=old.out(old.root(min(best,h))),entropy_price=old.out(old.root(best)),
        without_control=old.out(b+old.sigma*old.root(vals[0][2])),
        variance_uncorrected=old.out(vals[0][2]),control=str(p),matrix_control=str(q))
def record(name,data):
    f=base/(name+'.json')
    if f.exists():assert json.loads(f.read_bytes())==data
    else:
        with f.open('x')as w:
            json.dump(data,w,indent=1);w.write('\n')
if __name__=='__main__':
    l=Solver()
    table={};trial={'keys':[k.hex()for k in l.columns]};curve={}
    for cam in 'AB':
        table[cam]={};trial[cam]={};curve[cam]={}
        for tag in ('plus','minus'):
            x,a,s=l.fit(cam,tag)
            trial[cam][tag]=x
            curve[cam][tag]=s
            note=price(cam,tag,state=s)
            note.update(raw=[old.out(y)for y in a[0][4].values()],residual=[old.out(y)for y in a[-1][4].values()],
                        constant_shift=old.out(a[-1][1]),high=old.out(F(s['high'])))
            table[cam][tag]=note
            print(cam,tag,note['actual_fourth'],note['matrix_rms'],flush=True)
    record('trial',trial)
    record('curve',curve)
    record('checked',table)
