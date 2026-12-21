"""Two raw time-lag moments retained per early marker. Diagnostics only."""
from cache_end import *
def marks(E,src,N):
    root=base/code(E)
    vals=json.loads((root/'vals.json').read_bytes())
    vals=[(i,m,tuple(t))for i,m,t in vals]
    T0,nu=assign(E,src,vals,N)
    A=defaultdict(lambda:np.zeros((2,len(vals))))
    end=np.zeros(len(vals));orig=np.zeros(len(vals))
    for (T,p,early),v in T0.items():
        fac=np.exp(-sum(z.q(k)*(p-l+N.u)for k,l in early)/z.D)
        end+=(N.w*fac)@v
        orig+=N.w@v
        for l in range(p+1):
            u=N.u if l==p else 1.
            a=sum(z.q(k)for k,r in early if r<=l)/z.D
            c=sum(z.q(k)*(l-r)for k,r in early if r<=l)/z.D
            scalar=f.h*np.exp(-c)
            y=-np.expm1(-a*u)/a
            t=(y-u*np.exp(-a*u))/a
            mat=np.stack([scalar*N.w*y,scalar*N.w*((p-l+N.u)*y-t)])
            row=mat@v
            for k,r in early:
                if r<=l:A[k]+=row
    assert np.max(abs(orig-end-sum(f.q(k)*v[0]for k,v in A.items())))<2e-7
    tags=sorted(A)
    mass=np.vstack([end,*[A[k]for k in tags]])
    return tags,mass
def lag(E,src,N):
    dest,note=paths(E)
    tag=code(E)
    root=base/tag
    res=base/(tag+'.lag.bin')
    report=base/(tag+'.lag.json')
    if report.exists():return
    info=json.loads(note.read_bytes())
    kinds,C=marks(E,src,N)
    offs=0
    sha=sha256()
    print(tag,'cols',code(kinds),flush=True)
    with res.open('xb')as g:
        for j in range(info['parts']):
            data=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
            words=data['i']>>20
            start=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1]
            ind=data['i']%2**20
            freq=np.stack([np.add.reduceat(data['v']*y[ind],start)for y in C],axis=1)
            w,units=scaled(E,words[start],freq[:,0])
            ref=np.fromfile(dest,dtype=hdtype,offset=offs*16,count=len(w))
            assert np.array_equal(w['n'],ref['n']) and np.array_equal(w['h'],ref['h'])
            np.testing.assert_allclose(w['c'],ref['c'],rtol=2e-8,atol=1e-7)
            net=(freq[:,1:]*units[:,None]).astype('<f8').tobytes()
            g.write(net);sha.update(net)
            offs+=len(w)
    assert offs==sum(info['words'])
    cols=[f.abc[k]+str(t)for k in kinds for t in (0,1)]
    with report.open('x') as g:json.dump(dict(columns=cols,rows=offs,sha256=sha.hexdigest()),g,indent=1)
    print('LAG',tag,cols,offs,flush=True)
if __name__=='__main__':
    N=f.Nodes(10)
    for E,src in sorted(groups().items(),key=lambda x:len(x[0])):
        if not paths(E)[1].exists()or len(sys.argv)>1 and code(E)not in sys.argv:continue
        lag(E,src,N)
