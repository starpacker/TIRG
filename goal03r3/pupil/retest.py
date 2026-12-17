"""Optional PCG-indexed 64-direction rule from freeze.md. Only upper censoring."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from collections import defaultdict
from pathlib import Path
import numpy as np
import sys
here=Path(__file__).resolve().parent
def table(last):
    path=here/f'extra_{last}.npz'
    if not path.is_file():return {}
    with np.load(path) as ar:
        p=ar['rows']
        x=ar['maxima']
        assert len(np.unique(p))==len(p) and x.shape==(len(p),3,272)
        assert p.min()>=0 and p.max()<last*16384 and np.isfinite(x).all() and x.min()>0
        return dict(zip(map(int,p),x))
def ceiling(last,top,idx,tab=None):
    new=top.copy()
    if tab is None:tab=table(last)
    # Unretained values are censored at the 128th original order statistic.
    a,b,c=np.where(np.isin(idx,list(tab)))
    if len(a):
        add=np.array([tab[int(k)][i,j] for k,i,j in zip(idx[a,b,c],b,c)])
        new[a,b,c]=np.minimum(new[a,b,c],add)
    return np.maximum(top[0],np.sort(new,axis=0))
def priorities(last,top,idx,tab,pp,pp64):
    import tailprice as L
    now=ceiling(last,top,idx,tab)
    ans=defaultdict(float)
    for j in range(3):
        c=L.caps[j*2]
        original=L.schedule(top,pp,j)
        x=L.schedule(now,pp64,j)
        upper,trace=L.integrate([(v,p,(0,r,col)) for v,p,(r,col) in original]+[(v,p,(1,r,col)) for v,p,(r,col) in x],j,c)
        low,_=L.integrate([(v,p,(0,r,col)) for v,p,(r,col) in original]+[(L.F(top[0,j,col]),p,(1,r,col)) for v,p,(r,col) in x],j,c)
        print(j,'tail, best possible',float(upper),float(low),flush=True)
        # Rank orders close to the active survival envelope have higher priority.
        # This heuristic never enters a price or changes the full virtual experiment.
        for v,p,(r,col) in x:
            if r==128 or col==0 or v**(1 if j==2 else 2)<=c:continue
            allowed=next((float(w) for _,w,m,_ in trace if m<=p),float(v))
            factor=min(1.,allowed/float(v))
            if factor<.45:continue
            factor=factor**6
            val=float(v)**(1 if j==2 else 2)
            if p>1e-4 or p<1e-17:continue
            gain=(val-c)*float(p)*factor/(r*(.01 if j==2 else (1 if j==0 else .4)))
            for i in idx[-r:,j,col]:
                if int(i) not in tab:ans[int(i)]+=gain
    return sorted(ans,key=ans.get,reverse=True)
def grouped(rows):
    import tiles
    assert tiles.tile==64 and tiles.block==16384
    blocks=defaultdict(list)
    for k in rows:blocks[k//tiles.block].append(k%tiles.block)
    for b,ids in sorted(blocks.items()):
        rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([tiles.seed,b])))
        wanted=set(ids)
        # normal draws are variable-length. Skip by actually drawing original tiles.
        for start in range(0,max(ids)+1,64):
            x,_=tiles.draw(rng,64,True)
            for i in sorted(wanted.intersection(range(start,start+64))):
                yield b,i,x[i-start].copy()
def run(rows):
    import tiles
    env=tiles.Pupil()
    result={}
    for b,i,x in grouped(rows):
        rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([81660277900159289266854,b,i])))
        _,g=tiles.draw(rng,64,True)
        y=tiles.coeffs(env,np.tile(x,(64,1)),g)
        z=tiles.bound(y,tiles.scale,tiles.t)
        assert np.isfinite(z).all() and z.min()>=0
        result[b*16384+i]=z.max(0)*(1+1e-6)+np.array([.0001,.0001,.001])[:,None]
        if len(result)%25==0:print('checked',len(result),flush=True)
    return result
def main(last,limit):
    import tailprice as L
    top,idx,t,s=L.checked(last)
    tab=table(last)
    if limit<0:
        assert tab
        a=run(list(tab))
        assert all(np.array_equal(a[i],v) for i,v in tab.items())
        print('all stored maxima reproduced',len(a))
        return
    pp=L.probs(last,t,s)
    new=L.probs(last,t,s,True)
    ids=priorities(last,top,idx,tab,pp,new)
    print('potential indices',len(ids),'new request',limit,flush=True)
    if limit and ids:
        tab.update(run(ids[:limit]))
        path=here/f'extra_{last}.npz'
        temp=path.with_suffix('.tmp.npz')
        np.savez_compressed(temp,rows=sorted(tab),maxima=[tab[i] for i in sorted(tab)])
        temp.replace(path)
        priorities(last,top,idx,tab,pp,new)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
