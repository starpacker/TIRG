"""Combined finite polynomial certificate in 4671 columns, with a disk-backed stream."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
from pilot import *
from contextlib import ExitStack
from math import ceil
import struct,tempfile,zlib
NFILES=256
fmt=struct.Struct('=14sH16s')
P=10**31
def selected():
    coeff,ctrl=space4()
    for h in read('density_four/pilot')['proposed']:
        key=bytes.fromhex(h)
        assert key and key not in ctrl and key==c.canon(key) and c.mom(key)==c.zero
        ctrl[key]=0
    assert len(ctrl)==4671
    return coeff,list(ctrl)
def generate(coeff,cols,files):
    counter=0
    def emit(H,i,x):
        assert len(H)<=14
        k=zlib.crc32(H)%NFILES
        files[k].write(fmt.pack(H.ljust(14,b'\xff'),i,x.to_bytes(16,'little',signed=True)))
    for H,(l,r) in coeff.items():
        assert H and 0<=r-l<=F('2e-30')
        assert (l*U*10**6).denominator==1
        emit(H,len(cols),floor_int(l*10**6*P))
    for i,h in enumerate(cols):
        d=c.column(h)
        if len(h)<=4:assert F(d.get(b'',0),c.B)==c.S.final(c.dec(h),())
        else:assert not d.get(b'',0)
        for H,b in d.items():emit(H,i,b*P//c.B)
        if i%100==0:c.vertex.cache_clear()
        if i%500==499:print('columns',i+1,flush=True,file=sys.stderr)
    return sum(fp.tell() for fp in files)
def records(fp):
    fp.seek(0)
    for h,i,v in fmt.iter_unpack(fp.read()):
        yield h.rstrip(b'\xff'),i,int.from_bytes(v,'little',signed=True)
def propose(cols,files):
    import numpy as np
    from scipy.sparse import csr_matrix
    n=len(cols)
    d=np.zeros(n+1)
    d[-1]=13.5  # trial selection only
    gram=np.zeros((n+1,n+1))
    for pos,fp in enumerate(files):
        ids={}
        size=fp.seek(0,2)//fmt.size
        indices=np.empty(size,np.int32)
        rows=np.empty(size,np.int32)
        data=np.empty(size)
        wt=[]
        count=0
        for H,i,x in records(fp):
            if not x:continue
            if not H:d[i]+=x/P;continue
            row=ids.get(H)
            if row is None:
                row=ids[H]=len(ids)
                wt.append((c.mul(H)*500**(len(H)+1)/(c.orbit(H)*prod(c.q[i] for i in H)*c.rate(H)))**.5)
            indices[count]=i
            rows[count]=row
            data[count]=x/P*wt[row]
            count+=1
        X=csr_matrix((data[:count],(rows[:count],indices[:count])),shape=(len(ids),n+1))
        del ids,indices,rows,data,wt
        G=(X.T@X).tocoo()
        gram[G.row,G.col]+=G.data
        del X,G
        if pos%64==63:print('Gram bins',pos+1,flush=True,file=sys.stderr)
    diag=np.sqrt(np.diag(gram))
    gram/=diag[:,None]
    gram/=diag[None,:]
    from scipy.linalg import solve
    sol=solve(gram,d/diag,assume_a='pos',check_finite=False)/diag
    sol/=sol[-1]
    N=((sol*diag)@gram@(sol*diag))**.5
    print('proposal center and norm',float(d@sol)-d[-1],N,flush=True,file=sys.stderr)
    return [[h.hex(),str(round(float(sol[i])*U))] for i,h in enumerate(cols)]
def exact(cols,trial,files,size):
    assert [h.hex() for h in cols]==[h for h,x in trial]
    X=[int(x) for h,x in trial]+[U]
    e=len(cols)+20+ceil(F(sum(abs(x) for x in X[:-1]),P))
    n,nz,g=Counter(),Counter(),Counter()
    center=F()
    for pos,fp in enumerate(files):
        raw=defaultdict(int)
        for H,i,b in records(fp):
            x=X[i]
            raw[H]+=x*(b+int(x<0))//P
        center+=F(raw.pop(b'',0),U)
        for H,z in raw.items():
            m=len(H)
            y=abs(z)+e
            num=y*y*c.mul(H)*500**m
            den=U*U*c.orbit(H)*prod(c.q[k] for k in H)
            ds=c.rate(H)*den
            n[m]+=(grid*500*num+ds-1)//ds
            g[m]+=(grid*num+den-1)//den
            nz[m]+=1
        del raw
        if pos%64==63:print('exact bins',pos+1,flush=True,file=sys.stderr)
    h=j.root(F(sum(n.values()),grid))
    norm=j.root(F(sum(g.values()),grid))
    plus=center+F(e,U)
    info=read('density_resolve/split')['upper']
    E=F(info['E'])
    sigma=F(info['sigma'])
    fee=min(h*j.root(E),sigma*norm)
    return dict(unit='1e-6',source_coordinates=912,nonzero=771,controls=len(cols),
        output_orbits_by_degree=dict(sorted(nz.items())),coefficient_units=U,error_units=e,
        matrix_units=P,packed_bytes=size,merged_orbits=sum(nz.values()),
        center=[j.lower(center),j.upper(plus)],sobolev=j.upper(h),
        rms=j.upper(norm),upper2_by_degree={p:j.upper(F(v,grid)) for p,v in sorted(n.items())},
        energy_upper=info['E'],sigma_upper=info['sigma'],fee_energy=j.upper(h*j.root(E)),
        fee_L2=j.upper(sigma*norm),interval=[j.lower(center-fee),j.upper(plus+fee)],
        remaining_old={k:j.lower(v+center-fee) for k,v in deltas().items()},
        other_terms_unpriced=True,complete_sign=None)
def run():
    coeff,cols=selected()
    with ExitStack() as ctx:
        files=[ctx.enter_context(tempfile.TemporaryFile(buffering=65536)) for _ in range(NFILES)]
        size=generate(coeff,cols,files)
        print('bytes stored',size,flush=True,file=sys.stderr)
        if '--propose' in sys.argv:
            trial=propose(cols,files)
            with (folder/'trial.json').open('x',encoding='utf-8') as f:json.dump(trial,f,indent=1)
        else:trial=read('density_four/trial')
        return exact(cols,trial,files,size)
if __name__=='__main__':print(json.dumps(run(),indent=1))
