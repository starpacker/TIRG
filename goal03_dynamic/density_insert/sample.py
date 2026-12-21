"""Evaluate the common pre-drift derivative field on a spectral interpolation grid."""
from insert import *
from numpy.polynomial import chebyshev as ch
def grid(deg):return 378*(1+ch.chebpts1(deg))
def digest(p):
    h=sha256()
    with p.open('rb')as f0:
        while b:=f0.read(1<<20):h.update(b)
    return h.hexdigest()
def prepare(i,E,src,N,dest,params):
    cols,nu=merged(i,E,src,params,N)
    root=base/code(E)
    fn,note=paths(E)
    info=json.loads(note.read_bytes())
    assert digest(fn)==info['sha256']
    text=np.memmap(fn,dtype=hdtype,mode='r')
    start0=0
    with dest.open('xb')as out:
        for j in range(info['parts']):
            data=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
            words=data['i']>>20
            start=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1]
            ind=data['i']%2**20
            w,units=scaled(E,words[start],np.ones(len(start)))
            assert np.array_equal(text['h'][start0:start0+len(w)],w['h'])
            assert np.array_equal(text['n'][start0:start0+len(w)],w['n'])
            start0+=len(w)
            arr=np.empty((len(w),len(cols),cols.shape[1]))
            for k,t in enumerate(cols):
                for m,x in enumerate(t):
                    arr[:,k,m]=np.add.reduceat(data['v']*x[ind],start)*units
            arr.tofile(out)
    assert start0==len(text)
def feed(api,i,E,path,degree,j):
    text=np.memmap(paths(E)[0],dtype=hdtype,mode='r')
    rest=list(E);rest.remove(i)
    extra=bytes(idx[k]for k in rest)
    table=np.memmap(path,dtype='f8',mode='r').reshape((len(text),degree,1<<len(rest)))
    for a in range(0,len(text),32768):
        w=text[a:a+32768]
        amps=np.ascontiguousarray(table[a:a+len(w),j,:])
        n=api.insert(w.ctypes.data,len(w),extra,len(extra),amps.ctypes.data)
        assert n>=0,(n,j)
    return n
def run(symb,degree,dest):
    params=grid(degree)
    i=next(i for i in f.root if f.abc[i]==symb)
    N=f.Nodes(10)
    with tempfile.TemporaryDirectory(prefix='tirg-lagvec-')as tmp:
        fields={E:Path(tmp)/code(E)for E in groups()if i in E}
        for E,file in fields.items():
            prepare(i,E,groups()[E],N,file,params)
            print('input',symb,code(E),flush=True,file=sys.stderr)
        output=[]
        for j,p in enumerate(params):
            file=dest/f'{symb}{degree}_{j}'
            with setup(i)as api:
                for E,stage in fields.items():n=feed(api,i,E,stage,degree,j)
                s=np.zeros((8,4));t=np.zeros(8,dtype='u8')
                assert n==api.display(s.ctypes.data,t.ctypes.data,os.fsencode(file))
            assert file.stat().st_size==80*n
            output.append(dict(rows=t.tolist(),squared=s.tolist(),norm=np.sqrt(s.sum(axis=0)).tolist(),
                               sha256=digest(file),frequency=p))
            print('sample',symb,j,n,output[-1]['norm'][0],flush=True,file=sys.stderr)
    return output
if __name__=='__main__':
    args=sys.argv[1:]
    print(json.dumps(run(args[0],int(args[1]),Path(args[2])),indent=1))
