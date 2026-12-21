"""Rational stationary trial and exact prefix of R. Integer stream for degrees 6,7,8."""
from residual import *
from fractions import Fraction as F
from math import isqrt,ceil
from hashlib import sha256
T=10**12
D=10**18
P=1<<40
b=F('43.27802432937124')
eta=F('.632310375')
k=b/144
ell=1-eta-k
alpha=ell/k
assert 0<alpha<F(1,4) and __debug__
def up(v,z=18):
    j=ceil(v*10**z)
    return ('-'if j<0 else '')+str(abs(j)//10**z)+'.'+str(abs(j)%10**z).zfill(z)
def root(v):return F(isqrt((10**40*v)//1)+1,10**20)
def read(path):return json.loads((base.parent/(path+'.json')).read_bytes())
def metric(lam,a=alpha):
    if not lam:return F('2.88')
    return lam-144+a*lam if lam>144 else lam-144
def q2(v):return F(isqrt((v*T*T)//1),T)
def encoded(H):
    return bytes([H.count(61)])+bytes(i+1 for i in H if i!=61)
def low():
    src=read('density_adjoint4/g')
    mat=st.Matrix()
    h=mat.cols
    assert [bytes.fromhex(x[0])for x in src]==h[:848]
    g=[round(x[2]*T)for x in src]
    assert g[0]==T and max(abs(t)for t in g)==T
    Y=c.L**4*T
    a0=[z*500**len(v)*c.L**4//prod(c.q[i]for i in v)for v,z in zip(h,g)]
    assert a0[0]==Y
    def exact(i):
        u,v=mat.ptr[i:i+2]
        inds=mat.inds[u:v];codes=mat.codes[u:v]
        mask=inds<848
        return sum(mat.table[j]*a0[r]for j,r in zip(codes[mask].tolist(),inds[mask].tolist()))
    l=[F()]+[F(exact(i),Y*c.B)for i in range(len(h)-1)]
    w=[F(c.mul(z)*500**len(z),c.orbit(z)*prod(c.q[j] for j in z))for z in h]
    a=[F(x,Y)for x in a0]+[F()]*(len(h)-len(g))
    return h,dict(zip(h,g)),l,a,w
def small(h,l,a,w):
    row=Counter();vals=[]
    for H,u,v,t in zip(h,l,a,w):
        lam=F(c.rate(H),500)
        assert lam!=144
        d=metric(lam)
        s=u/d+2*k*v
        y=isqrt((s*s*abs(metric(lam,F()))*T*T/t)//1)
        vals.append(y if s>0 else -y)
        d0=len(H)
        row[d0,'sum2']+=u*u/t
        row[d0,'negative2']+=u*u/(lam*t)if lam else 0
        row[d0,'shifted']+=u*u/(d*t)
        row['mass2']+=v*v/t
        row['energy']+=v*v*lam/t
    assert max(map(abs,vals))<1<<55
    return vals,row
def setup(api,h,g,vals):
    raw=init(api,g)
    perm=b''.join(t[:123]for t in c.trans)
    q=ct.c_void_p;n=ct.c_int
    api.config.argtypes=[q,n,q,q,q]
    assert api.config(perm,0,None,None,None)==0
    freq=[]
    for d in range(6,9):
        for j in range(73):
            t=F(1487*d,500)+9*j
            m=abs(t-144)/metric(t)**2
            assert m<7
            freq.append(m*D//1)
    xx=expand(g)
    data=b''.join(v.ljust(4,b'\0')+bytes([len(v)])for v,z in xx)
    keys=b''.join(encoded(H).ljust(8,b'\0') for H in h)
    api.start.argtypes=[q,q,n,q,ct.c_int64,q,q,n,q]
    rc=api.start(struct.pack('<123i',*c.q),data,len(xx),struct.pack(f'<{len(xx)}q',*(z for H,z in xx)),round(c.S.lin*10**15),
        keys,struct.pack(f'<{len(vals)}q',*vals),len(vals),struct.pack(f'<{len(freq)}Q',*freq))
    assert rc==0,rc
    api.reduce.argtypes=[n,n,q,n,q,q,q]
    api.addrows.argtypes=[q,n]
    api.finish.argtypes=[q,q,q]
    return raw
def high(api,a,raw,d,left):
    if d==6 and left==3:
        fixed=sorted({c.canon(H[:i]+H[i+1:]) for H in a if len(H)==4 for i in range(4)})
    else:fixed=[H for H in a if len(H)==left]
    right=[];off=[];ranges={}
    for H in fixed:
        code=-sum(c.w[i] for i in H)
        if code not in ranges:
            p=len(right)
            if d-left==4:
                assert code==0
                right.extend(h for h in raw if len(h)==4)
            else:
                assert d-left==3 and code in c.ix
                right.extend(h for h,j in c.replacement(code,3))
            ranges[code]=(p,len(right))
        off.append((*ranges[code],c.orbit(H)))
    out=ct.create_string_buffer(73*32)
    ix=np.asarray(off,dtype=np.int32)
    rc=api.reduce(d,left,b''.join(fixed),len(fixed),b''.join(right),ix.ctypes.data,out)
    assert rc==0,rc
    v=[int.from_bytes(x,'little')for x, in struct.iter_unpack('16s',out.raw)]
    return list(zip(v[::2],v[1::2]))
def cross(api,space):
    meta=read('density_high/checked')['source']
    assert json.loads((space/'head.json').read_bytes())==meta
    assert meta['grid']==P and meta['n']==7959
    size=norm=0
    for j in range(128):
        buf=(space/f'p{j}').read_bytes()
        assert len(buf)%32==0
        size+=len(buf)//32
        z=np.frombuffer(buf,'<i8')[3::4]
        # Norm check by splitting each signed integer into two limbs.
        lo=z%(1<<22);hi=z//(1<<22)
        assert len(lo)<(1<<19)and np.max(np.abs(hi))<1<<22
        norm+=int(lo@lo)+(int(lo@hi)<<23)+(int(hi@hi)<<44)
        rc=api.addrows(buf,len(buf)//32);assert rc==0,rc
    assert size==meta['entries'] and norm==meta['norm2']
    def extract(buf):return [int.from_bytes(x,'little',signed=True)for x, in struct.iter_unpack('16s',buf.raw)]
    out=ct.create_string_buffer(7959*16);er=ct.create_string_buffer(7959*16);cnt=ct.create_string_buffer(9*8)
    api.finish(out,er,cnt)
    return dict(rhs=extract(out),radii=extract(er),counts=list(struct.unpack('<9Q',cnt.raw)))
def check(space):
    h,g,l,a,w=low()
    vals,row=small(h,l,a,w)
    assert 0<=row['mass2']-1
    with native('integer.c')as api:
        raw=setup(api,h,g,vals)
        hist={}
        for d in (6,7,8):
            pieces=[high(api,g,raw,d,j)for j in {6:[2,3],7:[3],8:[4]}[d]]
            hist[str(d)]=[]
            for i,v in enumerate(zip(*pieces)):
                lo=F(sum(a0 for a0,b0 in v),T*T);hi=F(sum(b0 for a0,b0 in v),T*T)
                assert 0<=lo<=hi and (not i%2 or not hi)
                lam=F(d*1487,500)+9*i
                p=metric(lam)
                row[d,'sum2']+=hi
                row[d,'negative2']+=hi/lam
                row[d,'shifted']+=(lo if p<0 else hi)/p
                if hi:hist[str(d)].append([i,int(lo*T*T),int(hi*T*T)])
        signed=cross(api,space)
    info={str(d):{key:up(row[d,key])for key in ('sum2','negative2','shifted')}for d in range(1,9)}
    q0=sum(row[d,'shifted']for d in range(1,9))
    e0=sum(row[d,'negative2']for d in range(1,9))
    print('shifted',up(q0),'negative2',up(e0),'rhs-grid',up(root(F(sum(v*v for v in signed['radii']),(T*P)**2))),flush=True)
    return dict(table=info,direct=up(q0),negative2=up(e0),sigma=up(root(row['mass2']-1)),energy=up(row['energy']),hist=hist,**signed)
if __name__=='__main__':
    result=check(Path(sys.argv[1]))
    if '--store'in sys.argv:
        with (base/'fixed.json').open('x',encoding='ascii')as f:json.dump(result,f,separators=(',',':'));f.write('\n')
    else:assert result==read('density_adjoint4/fixed')
