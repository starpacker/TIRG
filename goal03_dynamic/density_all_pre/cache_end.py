"""Optional transient signed endpoint cache for the Galerkin projection."""
from profile import *
from hashlib import sha256
base=Path(os.environ.get('TIRG_PRE_D3',str(Path(tempfile.gettempdir())/'tirg-pre-d3')))
rawrow=np.dtype([('i','<u8'),('v','<f8')])
hdtype=np.dtype([('n','u1'),('h','u1',7),('c','<f8')])
def paths(E):return base/(code(E)+'.bin'),base/(code(E)+'.done.json')
def scaled(E,keys,coefs):
    x=np.empty(len(keys),dtype=hdtype)
    x['h'][:]=255
    unit=np.zeros(len(keys));unit[:]=1.
    for n in range(1,8):
        ii=np.flatnonzero((keys<128**(n-1)) & (keys>=(128**(n-2) if n>=2 else 0)))
        for p in range(0,len(ii),24000):
            inds=ii[p:p+24000]
            digs=keys[inds]
            H=np.zeros((len(digs),n),np.uint8)
            for j in reversed(range(n-1)):
                H[:,j]=digs%128-1
                digs//=128
            xyz=-f.ix[H[:,:n-1]].sum(axis=1)-np.sum(E,axis=0)
            assert np.max(abs(xyz))<=3
            grid=np.full((7,7,7),255,np.uint8)
            grid[tuple(f.ix.T)]=np.arange(123)
            H[:,-1]=grid[tuple(xyz.T)]
            assert (H[:,-1]<123).all() and (H[:,1:]>=H[:,:-1]).all()
            s=np.zeros(len(inds))
            for g in f.stab(E):
                v=np.sort(sym[g][H],axis=1)
                s+=np.all(v==H,axis=1)
            var=iv[H].prod(axis=1)
            for j in range(1,n):var*=1+(H[:,j,None]==H[:,:j]).sum(axis=1)
            x['n'][inds]=n
            x['h'][inds,:n]=H
            unit[inds]=np.sqrt(len(f.stab(E))/(s*var))
    x['c']=coefs*unit
    return x,unit
def archive(api,ops,E,src,N):
    dest,note=paths(E)
    base.mkdir(exist_ok=True)
    root=base/code(E)
    root.mkdir(exist_ok=True)
    rows=[]
    def dump(data,glob,ix):
        tmp=root/(str(len(rows))+'.raw')
        data['i']=(data['i']>>20<<20)+glob[ix[data['i']%2**20]].astype(np.uint64)
        with tmp.open('xb')as g:data.tofile(g)
        rows.append(tmp)
    vals,M,info,m=calculate(api,E,src,ops,None,dump)
    T0,nu=assign(E,src,vals,N)
    end=np.zeros(len(vals))
    for (T,p,early),v in T0.items():
        fac=np.exp(-sum(z.q(k)*(p-l+N.u)for k,l in early)/z.D)
        end+=(N.w*fac)@v
    neg2=np.zeros(8);sq=np.zeros(8);count=Counter();sha=sha256()
    with dest.open('xb')as g:
        for path in rows:
            data=np.fromfile(path,dtype=rawrow)
            words=data['i']>>20
            start=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1]
            ind=data['i']%2**20
            mass=np.add.reduceat(data['v']*end[ind],start)
            word=words[start]
            w,unit=scaled(E,word,mass)
            ws=w.tobytes()
            g.write(ws);sha.update(ws)
            lam=nu[ind[start]]/1000.
            ms=mass*mass
            sq+=np.bincount(w['n'],weights=ms,minlength=8)
            neg2+=np.bincount(w['n'],weights=ms/lam,minlength=8)
            assert np.max(abs(lam-np.where(w['h']<123,q[np.minimum(w['h'],122)],0).sum(axis=1)/1000))<1e-10
    assert abs(sq.sum()-end@(M@end))<1e-7
    with (root/'vals.json').open('x')as g:json.dump(vals,g)
    info.update(sha256=sha.hexdigest(),parts=len(rows),sq=sq.tolist(),negative2=neg2.tolist())
    with note.open('x')as g:json.dump(info,g,indent=1)
    print('CACHE',code(E),sum(info['words']),note,flush=True)
def run_cache():
    ops=raw()
    N=f.Nodes(10)
    with compiled()as api:
        for E,src in sorted(groups().items(),key=lambda x:len(x[0])):
            if paths(E)[1].exists() or (len(sys.argv)>1 and code(E)not in sys.argv):continue
            archive(api,ops,E,src,N)
if __name__=='__main__':run_cache()
