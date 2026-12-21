"""A second, unconstrained proposal from the dual stationary residual."""
from price_sparse import *
def improve(dest,lag,space,new,ratio,counts):
    z=read('density_phase_lag/grids')
    old={bytes.fromhex(h):v for h,v in json.loads((dest/'trial.json').read_bytes()).items()}
    u=json.loads(gzip.decompress((dest/'overlap.json.gz').read_bytes()))
    xx=(np.array(z['inverse'],float)+ratio*np.array(u['inverse'],float))/X
    out={};base=0
    for n,count in zip((7,8),counts):
        t=np.fromfile(dest/f'rank{n}.bin',dtype)
        band=b.partition(space,n)
        index=cursor=0
        data=[]
        sums=Counter()
        with (lag/f'rows{n}.bin').open('rb')as f:
            for blob in iter(lambda:f.read(72*131072),b''):
                a=np.frombuffer(blob,dtype='V8,i4,i4,7f8')
                w=a['f3'][:,2]
                r=a['f1']/500
                words=np.frombuffer(blob,'>u8').reshape(-1,9)[:,0].copy()
                if n==7:words-=128
                labels=np.frombuffer(blob,'u1').reshape(-1,72)[:,:n-1]
                keys=np.zeros(len(labels),dtype='u8')
                for j in range(n-1):keys=(keys<<7)+labels[:,j]
                nxt=np.searchsorted(t['f0'],keys[-1],side='right')
                slab=t[index:nxt]
                index=nxt
                pos=np.searchsorted(keys,slab['f0'])
                assert np.array_equal(keys[pos],slab['f0'])
                move=np.zeros(len(r));move[pos]=slab['f3']/G
                end=np.searchsorted(band['f0'],words[-1],side='right')
                b1=band[cursor:end];cursor=end
                k=np.searchsorted(words,b1['f0'])
                assert np.array_equal(words[k],b1['f0'])
                adj=np.bincount(k,b1['f2']/Q*xx[abs(b1['f1'])-1],minlength=len(r))*np.sqrt(abs(r-144)/r)
                d=w+ratio*move+adj
                metric=np.where(r>144,r/np.maximum(1,(1+float(bl.alpha))*r-144),0)
                choice=d.copy()
                # Add back the OU diagonal at the currently selected coordinates.
                for j in pos:
                    h=bytes(a[j][0])[:n]
                    if h in old:choice[j]+=ratio*old[h]/Y*sqrt(r[j])*weight(h,int(a['f2'][j]))
                scores=choice*choice*metric
                for tag,x in zip(('source','uncorrected','residual','new'),(w,w+ratio*move,d,choice)):
                    sums[tag]+=float(metric@(x*x))
                ids=np.argpartition(scores,-min(count,len(scores)))[-count:]
                data.extend((float(scores[j]),bytes(a[j][0])[:n],float(choice[j]),float(r[j]),int(a['f2'][j]))for j in ids if scores[j]>0)
                if len(data)>4*count:data=sorted(data,reverse=True)[:count]
        assert index==len(t)and cursor==len(band)
        del band
        ranked=sorted(data,reverse=True)[:count]
        print(n,sums,flush=True)
        for k0 in [500,1500,3000,5000,10000,count]:
            print(k0,sums['new']-sum(x[0]for x in ranked[:k0]),flush=True)
        block={h.hex():round(Y*v/(sqrt(r0)*weight(h,o)))for score,h,v,r0,o in ranked}
        print('related',len(set(block)&set(h.hex()for h in old)),max(map(abs,block.values())),flush=True)
        out.update(block)
    with (new/'trial.json').open('x')as f:json.dump(out,f,indent=1);f.write('\n')
if __name__=='__main__':
    improve(*map(Path,sys.argv[1:5]),float(sys.argv[5]),list(map(int,sys.argv[6:8])))
