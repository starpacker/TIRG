"""Direct signed enumeration in a few fixed, non-random test polynomials."""
from gram import *
@cache
def fresh(k,d):
    left=np.indices((123,)*(d-1)).reshape(d-1,-1)
    p=f.ix[k]-f.ix[left].sum(axis=0)
    take=(p*p).sum(axis=1)<=9
    indices=np.full((7,7,7),-1);indices[tuple(f.ix.T)]=np.arange(123)
    last=indices[tuple(p[take].T)]
    assert min(last)>=0
    return np.column_stack([left[:,take].T,last])
def enumerate_direct(group,raw,H,d):
    weights={}
    for k,row in enumerate(H):
        images={tuple(sorted(map(int,g[row])))for g in group}
        for w in images:
            for j,x in enumerate(w):
                R=w[:j]+w[j+1:]
                u0=fresh(x,d)
                left=np.broadcast_to(R,(len(u0),len(R)))
                data=np.sort(np.hstack([left,u0]),axis=1)
                coeff=(-.412-.18*(f.ix[u0[:,0]]*f.ix[u0[:,1]]).sum(axis=1))if d==2 else np.full(len(data),-1/6)
                mult=raw[k]/len(images)
                codes=encode(data.astype('u8'))
                unique,idx0,rev=np.unique(codes,return_index=True,return_inverse=True)
                z0=np.bincount(rev,weights=coeff)
                nu=np.prod(iv[data[idx0]],axis=1)
                for l in range(1,data.shape[1]):nu*=1+np.sum(data[idx0,:l]==data[idx0,l:l+1],axis=1)
                for code,v in zip(unique,np.sqrt(nu)*z0*mult):
                    weights[code]=weights.get(code,0.)+v
    return weights
def audit():
    rec={}
    with compiler()as fn:
        for i in (f.root[0],f.root[2]):
            group=sym[list(f.stab((i,)))]
            leg=122-idx[i]
            forms=[]
            for k in (3,4):
                def canon(h):return min(tuple(sorted(map(int,g[list(h)])))for g in group)
                H=[canon([leg]+[61]*k),canon([leg,52,70]+[61]*(k-2)),canon([leg,leg,122-leg]+[61]*(k-2))]
                q=np.array([.3,-.7,.61])
                forms.append((np.array(H,np.uint8),np.tile(q[:,None],(1,30))))
            data={3:forms[0],4:forms[1]}
            fields={}
            for n,d in ((6,3),(6,2),(7,3)):
                H,V=data[n-d]
                fields[n,d]=enumerate_direct(group,V[:,0],H,d)
            rows=[]
            for n,d,e in ((6,3,3),(6,2,2),(6,3,2),(7,3,3)):
                left=fields[n,d];right=fields[n,e]
                t=sum(v*right.get(k,0.)for k,v in left.items())
                y=evaluate(fn,i,data,n,d,e)
                gap=np.max(abs(y.sum(axis=0)-t))/abs(t)
                print(i,n,d,e,'exact',t,'relative',gap,flush=True)
                assert gap<1e-10
                rows.append(dict(n=n,d=d,e=e,literal=t,terms=y[:,0].tolist(),relative=float(gap)))
            rec[code_name(i)]=rows
    return rec
def code_name(i):return f.abc[i]
if __name__=='__main__':
    receipt=dest/'audit.json'
    v=audit()
    if '--store' in sys.argv:
        with receipt.open('x',encoding='ascii')as g:json.dump(v,g,indent=1);g.write('\n')
    if receipt.exists():
        old=json.loads(receipt.read_bytes())
        for s,r in v.items():
            for a,b in zip(r,old[s]):np.testing.assert_allclose(a['terms'],b['terms'],rtol=1e-8,atol=1e-14)
