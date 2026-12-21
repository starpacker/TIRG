"""Pair sector. Compute the signed time Gram on the full sixth-rank output."""
from pair import *
import zipfile
def array(p,name):
    # Only for the local, uncompressed np.savez matrices.
    with zipfile.ZipFile(p)as h,p.open('rb')as stream:
        item=h.getinfo(name+'.npy')
        assert item.compress_type==zipfile.ZIP_STORED
        stream.seek(item.header_offset+26)
        sizes=np.frombuffer(stream.read(4),'<u2')
        stream.seek(int(sizes.sum()),1)
        assert np.lib.format.read_magic(stream)==(1,0)
        shape,fort,dtype=np.lib.format.read_array_header_1_0(stream)
        assert not fort and not dtype.hasobject
        return np.memmap(p,dtype=dtype,mode='r',shape=shape,offset=stream.tell())
class Pairs6:
    def __init__(self,E,folder):
        self.E=E
        paths=sorted(folder.glob('r6_*_'+code(E)+'.npz'))
        assert len(paths)==(2 if code(E)in ['dd','da']else 1)
        aligned=[];self.times=[];self.info={}
        for p in paths:
            with np.load(p)as z:
                self.info[p.stem]=dict(emissions=int(z['count']),loss=float(z['loss']))
                L=z['L']
                if self.times:assert list(z['labels'])==self.names
                else:self.names=list(map(str,z['labels']))
            ids=array(p,'ids');X=array(p,'table')
            assert len(ids)==len(X)
            self.info[p.stem]['slots']=len(ids)
            assert np.all(ids%4<len(L))
            for i,t in enumerate(L):
                mask=np.flatnonzero(ids%4==i).astype('i4')
                self.times.append(t)
                aligned.append((ids[mask]>>2,mask,X))
        self.time=np.concatenate(self.times,axis=-1)
        self.ids=np.unique(np.concatenate([v[0]for v in aligned]))
        self.align=[]
        for key,ix,X in aligned:
            index=np.searchsorted(self.ids,key)
            row=np.full(len(self.ids),-1,'i4')
            row[index]=ix
            assert np.sum(row>=0)==len(index)
            self.align.append((row,X))
        self.info['union']=len(self.ids)
    def blocks(self):
        for k in range(0,len(self.ids),65000):
            b=slice(k,k+65000)
            ids=self.ids[b]
            n,freq,w=metrics(ids,self.E[0],self.E[1:])
            assert np.all(n==6)
            obs=np.rint((freq-6*2.974)/9).astype(int)
            assert np.all((obs>=1)&(obs<=54)) and np.max(abs(freq-6*2.974-9*obs))<1e-10
            x=np.hstack([np.where(row[b,None]>=0,Y[row[b]],0.)for row,Y in self.align])
            yield ids,obs-1,w,x
    def result(self):
        d=self.time.shape[-1]
        grams=np.zeros((54,d,d))
        for ids,freq,w,X in self.blocks():
            for i in np.unique(freq):
                b=freq==i;Y=X[b]
                grams[i]+=Y.T@(Y*w[b,None])
        C=self.time@grams@self.time.transpose(0,2,1)
        V=C.sum(axis=0)
        t=np.sqrt(np.maximum(0,np.diag(V)))
        modes=np.linalg.eigvalsh(V)[::-1]
        old=json.loads((pairhome/'rough.json').read_bytes())['data'][code(self.E)]['pre'][0]
        assert max(t-np.array(old))<1.e-9
        N=f.Nodes(10)
        return dict(info=self.info,labels=self.names,by_frequency=np.diagonal(C,axis1=1,axis2=2).tolist(),
                    gram=V.tolist(),spectrum=modes.tolist(),exact_screen=float(t.reshape(-1,10).sum(axis=0)@N.w),
                    previous=float(np.array(old).reshape(-1,10).sum(axis=0)@N.w),time=t.tolist())
def run(folder,select):
    groups2={code(E):E for E in groups()if len(E)==2}
    data={}
    for s in (select or list(groups2)):
        d=Pairs6(groups2[s],folder).result()
        print(s,d['info'],d['exact_screen'],d['previous'],file=sys.stderr,flush=True)
        data[s]=d
    return data
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1]),sys.argv[2:]),separators=(',',':')))
