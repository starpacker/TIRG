"""Assemble per-rank and kinetic-sector envelopes of the no-contact OU mark."""
from pure import *
from account import metrics
def read(k):
    return json.loads((here_insert/(k+'.json')).read_bytes())
def bins(symbol,path):
    i=next(k for k in f.root if f.abc[k]==symbol)
    a=read('actual_'+symbol)
    dest=path/(symbol+'actual')
    assert digest(dest)==a['sha256']
    x=np.fromfile(dest,dtype='u8,f8')
    ox=np.zeros((10,11,91))
    for m in (1,2,3,4,5):
        v=x[(x['f0']>>56)==m]
        w=v['f0']%(1<<56)+sum(1<<(7*j)for j in range(m))
        deg,rate,var=metrics(w,i)
        assert np.all(deg==m)
        j=m+1-sum(((w>>(7*t))%128)==62 for t in range(m))
        k=np.rint((rate+f.q(i)-(m+1)*2.974)/9).astype(int)
        assert np.all(k%2==0)
        np.add.at(ox[m],(j,k),var*v['f1']**2)
        assert abs(np.sqrt(ox[m].sum())-a['norm'][str(m)][1])<1e-10
    p=np.zeros((3,*ox.shape))
    for b,m,j,k,v in read('pure_'+symbol)['bins']:
        if m>=6 and (b==3 or m>=8):p[b-1,m,j,k]=v
    for m,j,k,v in read('small_'+symbol)['bins']:
        if m>=6:p[0,m,j,k]=v
    for m,j,k,v in read('pairs_'+symbol)['bins']:
        if m>=6:p[1,m,j,k]=v
    ox[6:]=np.square(np.sqrt(p[:,6:]).sum(axis=0))
    return ox
def assemble(path):
    output={}
    data=[]
    for i,n in zip('acd',[6,24,12]):
        y=bins(i,path)
        output[i]=np.sqrt(y.sum(axis=(1,2))).tolist()
        data.append(y/n)
    v=sum(data)
    output['averaged']=np.sqrt(v.sum(axis=(1,2))).tolist()
    output['table']=[[int(m),int(j),int(k),v[m,j,k]] for m,j,k in zip(*np.nonzero(v))]
    return output
if __name__=='__main__':print(json.dumps(assemble(Path(sys.argv[1])),separators=(',',':')))
