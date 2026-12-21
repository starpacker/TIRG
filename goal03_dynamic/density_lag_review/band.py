"""Independent sparse dual import. Sort the band first, stream ranks and reprice all columns."""
from audit_sparse import F,table,base,read,temp,here,sys,np,json,os,Path
from math import isqrt
from collections import Counter
space=Path(os.environ.get('TIRG_AUDIT_GRAM',temp/'tirg-gram-vqffc6_3'))
record=np.dtype([('h','u1',(16,)),('col','<i8'),('x','<i8')])
small=np.dtype([('word','<u8'),('col','<i4'),('x','<i8')])
def shards(group):
    out={n:[] for n in group}
    for i in range(128):
        a=np.fromfile(space/f'p{i}',dtype=record)
        h=a['h']
        length=h[:,0]+np.count_nonzero(h[:,1:],axis=1)
        for n in group:
            b=a[length==n]
            # Fill omitted zero slots and sort before dropping the last, momentum-fixed label.
            t=b['h'][:,1:n+1].copy()
            t[t==0]=62
            t.sort(axis=1)
            assert np.all(t<=123)
            c=np.empty(len(b),small)
            key=np.zeros(len(b),'u8')
            for j in range(n-1):
                key<<=7
                key|=t[:,j]-1
            c['word']=key
            c['col']=b['col']
            c['x']=b['x']
            out[n].append(c)
    return out
def consume(n,blocks,output):
    vals=np.concatenate(blocks)
    blocks.clear()
    iv=np.argsort(vals['word'])
    x=vals[iv].copy()
    del vals,iv
    w=x['word'].copy()
    count=0
    pos=0
    turn=Counter()
    alpha=144*(1-F('.632310375'))/F('43.27802432937124')-1
    def coeff(j):
        v=F(1487*n+4500*j,500)
        d=v-144
        y=v*(1+alpha*(d>0))-144
        return (1 if y>0 else -1)*isqrt(v*abs(d)*(1<<96)//(y*y))
    f=[coeff(j) for j in range(9*n+1)]
    start=-1
    with (base/f'rank{n}.bin').open('rb')as fp:
        while len(b:=np.fromfile(fp,dtype=table,count=500000)):
            k=b['k'].copy()
            assert int(k[0])>start and np.all(k[1:]>k[:-1])
            start=int(k[-1])
            last=np.searchsorted(w,k[-1],'right')
            if last==pos:continue
            m=x[pos:last]
            ix=np.searchsorted(k,m['word'])
            good=k[ix]==m['word']
            u=m[good]
            a=b[ix[good]]
            pos=last
            count+=len(a)
            assert np.array_equal(u['col']>0,a['freq']<72000)
            j=(a['freq']-1487*n)//4500
            for i,r,v,l in zip(j.tolist(),a['v'].tolist(),u['x'].tolist(),u['col'].tolist()):
                vf=r*f[i]
                value=(abs(vf)>>48)*v*(1-2*(vf<0))
                output[abs(l)-1]+=value
                turn['low'if l>0 else'high']+=abs(value)
    return count,dict(turn)
def main():
    prior=read('overlap')
    vector=[0]*7959
    diag={}
    for group in (list(range(3,9)),[9,10]):
        rows=shards(group)
        for d in group:
            count,mass=consume(d,rows.pop(d),vector)
            assert prior['hits'][d-3]==count
            diag[str(d)]=dict(matches=count,absolute=mass)
            print(d,count,mass,flush=True)
    assert vector==prior['rhs']
    return dict(rows=diag,columns=len(vector),square=sum(v*v for v in vector))
if __name__=='__main__':
    assert __debug__
    d=main()
    path=here/'band.json'
    if '--store'in sys.argv:
        with path.open('x')as fp:json.dump(d,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==d
