"""Exact trial forms for the residual of the four-chaos stationary projection."""
from pathlib import Path
import sys,json
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_adjoint4'))
import certificate as r
from certificate import F, k, ell, alpha, b, eta, T, P, np, ct, struct, up
assert __debug__
def raw1():
    a=r.st.Matrix()
    for i,h in enumerate(a.cols):
        if not i: yield F();continue
        start,end=map(int,a.ptr[i-1:i+1])
        z=sum(a.table[int(a.codes[j])] for j in range(start,end)if a.inds[j]==0)
        assert len(h)<=4 or z==0
        yield F(z,r.c.B)
def form(h,l,a,w,one,hist):
    A=np.zeros((5,5),dtype=object)
    H=Q=V=V1=0
    for u,x,y,ww,j in zip(h,l,a,w,one):
        lam=F(r.c.rate(u),500)
        d=r.metric(lam)
        neg=x if lam and lam<144 else F()
        v=np.array([x,F(not u),neg,x+(2*(1-eta)*lam-2*b)*y*bool(u),j],dtype=object)
        A+=np.outer(v,v)/(d*ww)
        if neg:A[2,2]+=neg**2/(alpha*lam*ww)
        H+=lam*y*y/ww
        Q+=y*y/ww
        V+=x*y/ww
        V1+=j*y/ww
    for key,st in hist.items():
        n=int(key)
        assert n in (6,7,8)
        for h0,lo,hi in st:
            lam=F(1487*n,500)+9*h0
            d=r.metric(lam)
            assert 0<=lo<=hi
            v=np.array([1,0,int(d<0),1,0],dtype=object)
            A+=np.outer(v,v)*F(lo if d<0 else hi,T*T)/d
            if d<0:A[2,2]+=F(hi,T*T)/(alpha*lam)
    A[3,3]+=4*k*(b*Q-(1-eta)*H-V)
    A[4,4]+=4*k*b
    A[3,4]+=4*k*(b-V1/2);A[4,3]=A[3,4]
    A[0,3]-=2*k*V;A[3,0]=A[0,3]
    assert np.array_equal(A,A.T)
    return [[str(v)for v in row]for row in A]
def extract(buf):
    return [int.from_bytes(v,'little',signed=True)for v, in struct.iter_unpack('16s',buf.raw)]
def cross(space,h,g,l,a,w,one):
    # The three compact sources are 1, [chi-2kD']g (excluding chi at the constant), and 2V.
    trial={}
    for u,wt,y,j in zip(h,w,a,one):
        if len(u)>4:continue
        lam=F(r.c.rate(u),500)
        d=r.metric(lam)
        raw=[F(not u),y*((2*(1-eta)*lam-2*b)*bool(u)-2*k*d),j]
        def scaled(x):
            z=r.isqrt((x*x*abs(r.metric(lam,F()))*T*T/(d*d*wt))//1)
            return z if x/d>0 else -z
        trial[r.encoded(u).ljust(16,b'\0')]=list(map(scaled,raw))
    cs=[[0]*7959 for _ in range(3)]
    es=[[0]*7959 for _ in range(3)]
    vals,_=r.small(h,l,[F()]*len(a),w)
    totals=0
    with r.native('integer.c')as api:
        r.setup(api,h,g,vals)
        for j in range(128):
            buf=(space/f'p{j}').read_bytes()
            z=np.frombuffer(buf,dtype=[('key','16u1'),('i','<i8'),('v','<i8')])
            filt=z['i']>0
            n=int(filt.sum())
            totals+=n
            rc=api.addrows(z[filt].tobytes(),n)
            assert rc==0,rc
            for name,col,val in struct.iter_unpack('<16sqq',buf):
                if name not in trial:continue
                for arr,err,p in zip(cs,es,trial[name]):
                    ix=abs(col)-1
                    arr[ix]+=p*val
                    err[ix]+=abs(val)+1+abs(p)
        out=ct.create_string_buffer(7959*16);er=ct.create_string_buffer(7959*16);cnt=ct.create_string_buffer(9*8)
        api.finish(out,er,cnt)
        assert totals==667745
    return [cs[0],extract(out),cs[1],cs[2]],[es[0],extract(er),es[1],es[2]]
def check(space):
    h,g,l,a,w=r.low()
    one=list(raw1())
    assert len(one)==len(h)
    fixed=r.read('density_adjoint4/fixed')
    A=form(h,l,a,w,one,fixed['hist'])
    assert up(F(A[0][0]))==fixed['direct']
    v,e=cross(space,h,g,l,a,w,one)
    def expand(l0,data):
        v1,v2,v3,v4=data
        return [l0,v1,v2,[i+j for i,j in zip(l0,v3)],v4]
    return dict(matrix=A,rhs=expand(fixed['rhs'],v),width=expand(fixed['radii'],e))
if __name__=='__main__':
    data=check(Path(sys.argv[1]))
    path=place/'forms.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(data,f,separators=(',',':'));f.write('\n')
    else:assert json.loads(path.read_bytes())==data
    print('Checked 5x5 forms including the two Q controls',data['matrix'][0][0][:20])
