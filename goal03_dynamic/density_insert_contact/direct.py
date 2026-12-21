"""Unexchanged OU marker, integrated either directly or on same nine-node grid."""
from signed import *
from numpy.polynomial import chebyshev as ch
def evaluate_direct(T,i,ids,M,N,total):
    grid=ch.chebpts1(9)
    inv=np.linalg.inv(ch.chebvander(grid,8))
    W=[split(int(t))for t in ids]
    lm=np.array([parse(i,H)[1]for mask,H in W])
    y=np.zeros((len(ids),2))
    for (t,p,early),a in T.items():
        for j,(b,t0)in enumerate(early):
            if b!=i:continue
            z=M@a.T
            for m in range(4):
                ix=np.flatnonzero(ids%4==m)
                if not len(ix):continue
                u,r=np.unique(lm[ix],return_inverse=True)
                F=moment(p,early,j,m,np.r_[u,378*(1+grid)],p+N.u)
                g=ch.chebvander(u/378-1,8)@inv@F[-9:]
                y[ix,0]+=(F[r]*z[ix])@N.w
                y[ix,1]+=(g[r]*z[ix])@N.w
    for (_,h),v in zip(W,y):
        k=len(h)<<56
        for j,x in enumerate(reversed(h)):k+=int(x)<<(7*j)
        total[k]+=v
def check(dest,save=None):
    N=f.Nodes(10)
    total=defaultdict(lambda:defaultdict(lambda:np.zeros(2)))
    ops=raw()
    with native()as api:
        for E,src in sorted(groups().items(),key=lambda x:-len(x[0])):
            T,mats,seen=collect(api,E,src,ops,N,4)
            print(code(E),[(f.abc[i],m.shape,m.nnz,seen[i])for i,(k,m)in mats.items()],flush=True)
            for i,(ids,M)in mats.items():evaluate_direct(T,i,ids,M,N,total[i])
            del T,mats
    out={}
    for i,allrows in total.items():
        s=f.abc[i]
        raw0=np.fromfile(dest/(s+'actual'),dtype='u8,f8')
        contact=np.fromfile(folder/(s+'contact'),dtype='u8,f8,f8')
        base0=raw0[raw0['f0']>>56<=4]
        keys=np.array(sorted(allrows),dtype='u8')
        assert np.array_equal(keys,np.sort(base0['f0']))
        assert np.array_equal(keys,np.sort(contact['f0']))
        a=base0[np.argsort(base0['f0'])]['f1']
        b=contact[np.argsort(contact['f0'])]['f2']
        x,y=np.array([allrows[int(k)]for k in keys]).T
        if save:
            arr=np.empty(len(keys),dtype='u8,f8,f8')
            arr['f0']=keys;arr['f1']=x;arr['f2']=y
            with (save/(s+'old')).open('xb')as fh:arr.tofile(fh)
        result={}
        for n in range(1,5):
            use=(keys>>56)==n
            k=keys[use]%(1<<56)+sum(1<<(7*j)for j in range(n))
            d,r,v=metrics(k,i)
            def size(z):return np.linalg.norm(z[use]*np.sqrt(v)).item()
            entry=dict(words=int(sum(use)),true_lambda=size(x),pilot9=size(y),interpolation=size(x-y),
                       uncorrected_difference=size(a-y),corrected_difference=size(a+b-y))
            result[n]=entry
        out[s]=result
        print(s,result,flush=True)
    return out
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('dest',type=Path)
    parser.add_argument('--save',type=Path)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=check(args.dest,args.save)
    key=folder/'direct.json'
    if args.write:
        with key.open('x',encoding='ascii')as f0:json.dump(result,f0,indent=1);f0.write('\n')
    elif key.exists():
        old=json.loads(key.read_bytes())
        for s,row in result.items():
            for n,d in row.items():
                for k,x in d.items():np.testing.assert_allclose(old[s][str(n)][k],x,rtol=5e-7,atol=2e-11)
