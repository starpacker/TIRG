"""Compress the exact projected generator once, apply many low-rank updates."""
import response as r
import numpy as np
from array import array
import struct
from response import pl,grid,c,here,json,sys,gzip,s,root,F,up,down,Counter
assert __debug__ and sys.byteorder=='little' and array('H').itemsize==2 and array('I').itemsize==4
path=here/'operator.gz'

def build(store=False):
    code={}
    rows=array('H')
    values=array('I')
    ptr=array('I',[0])
    cols=r.keys()
    for i,col in enumerate(r.generator(cols)):
        if i%512==0:c.vertex.cache_clear()
        for k,x in col:
            rows.append(k)
            values.append(code.setdefault(x,len(code)))
        ptr.append(len(rows))
    assert len(rows)==2509761 and len(ptr)==len(cols)
    head=json.dumps([c.B,[H.hex()for H in cols],list(code)],separators=(',',':')).encode()
    v=struct.pack('<Q',len(head))+head+ptr.tobytes()+rows.tobytes()+values.tobytes()
    if store and not path.exists():
        with path.open('xb') as f:f.write(gzip.compress(v,compresslevel=5,mtime=0))
    assert gzip.decompress(path.read_bytes())==v
    return dict(columns=len(cols)-1,entries=len(rows),integers=len(code),raw_bytes=len(v),
        gzip_bytes=path.stat().st_size)
class Matrix:
    def __init__(self):
        raw=gzip.decompress(path.read_bytes())
        n,=struct.unpack_from('<Q',raw)
        den,H,self.table=json.loads(raw[8:8+n])
        self.cols=[bytes.fromhex(h)for h in H]
        assert self.cols==r.keys() and den==c.B
        self.ptr=np.frombuffer(raw,'<u4',len(H),8+n)
        size=int(self.ptr[-1])
        off=8+n+4*len(H)
        self.inds=np.frombuffer(raw,'<u2',size,off)
        self.codes=np.frombuffer(raw,'<u4',size,off+2*size)
        assert off+6*size==len(raw) and max(self.table)<2**4096
    def __iter__(self):
        for a,b in zip(self.ptr,self.ptr[1:]):
            yield list(zip(self.inds[a:b].tolist(),map(self.table.__getitem__,self.codes[a:b].tolist())))
    def solve(self,change):
        n=len(self.cols)
        tab=np.array([x/c.B for x in self.table])
        mat=r.csc_matrix((tab[self.codes],self.inds,self.ptr),shape=(n,n-1))
        w=np.array([(c.mul(h)*500**len(h)/(c.orbit(h)*r.prod(c.q[i]for i in h)))**.5 for h in self.cols[1:]])
        q=np.array([c.rate(h)/500. for h in self.cols[1:]])
        b=np.array([sum(change.get(h,(0,0)))/(2*grid) for h in self.cols[1:]])
        A=(-mat[1:]).multiply(w[:,None]).multiply((1/(w*q))[None,:]).tocsr()
        y,info=r.gmres(A,w*b,rtol=1e-12,atol=0.,restart=25,maxiter=10)
        assert info==0
        return {h:round(float(u)*grid)for h,u in zip(self.cols[1:],y/(w*q))}
def join(*sources):
    combined={}
    for data in sources:
        for h,(a,b)in data.items():
            assert a<=b
            l,v=combined.get(h,(0,0))
            combined[h]=l+int(a),v+int(b)
            assert int(a)==a and int(b)==b
    return combined
def standalone(note):
    inc=F(note['increment_residual'])
    a=note['raising']
    six=F(a.get('(4, 6)','0'))+F(a.get('(5, 6)','0'))
    seven=F(a.get('(5, 7)','0'))
    h=root(inc**2+six**2+seven**2)
    E=F(s.read('density_high/summary')['bands']['144']['energy'])
    fee=h*root(E)
    l,u=map(F,note['increment_center'])
    return dict(negative=up(h),physical=up(fee),interval=[down(l-fee),up(u+fee)])
def update(*sources,trial=None):
    "Inputs are additive maps from canonical bytes to closed intervals of integers in micro-units times 10**28."
    change=join(*sources)
    m=Matrix()
    x=m.solve(change)if trial is None else trial
    report,inc=r.price(m.cols,m,change,x)
    return dict(shared=report,standalone=standalone(report)),inc,x
def run():
    if '--build'in sys.argv:print(build('--store'in sys.argv),file=sys.stderr,flush=True)
    rows=pl.source(here.parent/'density_seven_low'/'returned.json.gz')
    trial={bytes.fromhex(h):x for h,x in json.loads(gzip.decompress((here/'control.json.gz').read_bytes()))}
    a,y,_=update(rows,trial=trial)
    assert a['shared']==s.read('density_patch/checked')
    r.compress(here/'increment.json.gz',y)
    return a['standalone']
if __name__=='__main__':print(json.dumps(run(),indent=1))
