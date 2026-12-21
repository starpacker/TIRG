"""Independent inverse vertex and exact high-grade signed overlaps. Existing inputs only."""
from fractions import Fraction as F
from collections import Counter
from itertools import product,permutations,combinations
from math import factorial,prod
import gzip,json,os,sys
import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
src=here.parent/'density_lag_sparse'
read=lambda name:json.loads(gzip.decompress((src/(name+'.json.gz')).read_bytes()))
temp=Path(os.environ.get('TEMP','/tmp'))
base=Path(os.environ.get('TIRG_AUDIT_RANK',temp/'tirg-rank2-ojtyusx6'))
lag=Path(os.environ.get('TIRG_AUDIT_LAG',temp/'tirg-phasecore-0895ad'/'lag'))
ball=tuple(k for k in product(range(-3,4),repeat=3) if sum(i*i for i in k)<=9)
energy=tuple(9*sum(i*i for i in k)for k in ball)
m,beta,g=F('2.974'),F('.824'),F('.02')
q=tuple(m+v for v in energy)
bias=-beta-beta**3/6+sum((g*k-beta/2)/u for k,u in zip(energy,q))
lin=m-1-(beta**2+sum(1/u for u in q))/2
assert abs(bias*10**18-1419109492866404)<=F(1,2)
assert abs(lin*10**18+58769888224593)<=F(1,2)
act=tuple(bytes.maketrans(bytes(range(123)),bytes(ball.index(tuple(t*k[a]for a,t in zip(p,s)))for k in ball))
          for s in product((-1,1),repeat=3)for p in permutations(range(3)))
def orbit(h):return {bytes(sorted(h.translate(t)))for t in act}
def mult(h):return prod(factorial(i)for i in Counter(h).values())
def mom(word):return tuple(sum(ball[j][i]for j in word)for i in range(3))
def recover(k,n):
    z=bytes((k>>(7*i))&127 for i in reversed(range(n-1)))
    return z+bytes([ball.index(tuple(-x for x in mom(z)))])
def rank(h,y):
    # Target fixed prior to forming the list of possible parents.
    z=F()
    n=len(h)
    nh=len(orbit(h))
    if h in y:z=-sum(q[i]for i in h)*y[h]
    counts=Counter()
    for d in (7,8):
        for r in (0,1):  # annihilation legs, at most one in this sector.
            l=n-d+1+r
            p=l+r
            if not 0<=l<=p<=3:continue
            for free in set(combinations(h,l)):
                spectator=list(h)
                for v in free:spectator.remove(v)
                for contracted in ([(i,)for i in range(123)]if r else [()]):
                    force=mom(free+tuple(122-i for i in contracted))
                    if force not in ball:continue
                    i=ball.index(force)
                    par=bytes(spectator)+bytes(contracted)+bytes([i])
                    reps=orbit(par)
                    M=min(reps)
                    if M not in y:continue
                    # Choose differentiated leg first, then any contracted spectator.
                    ways=par.count(i)
                    for j in contracted:ways*=par.count(j)-int(i==j)
                    w=[bias,lin,F(sum(energy[x]for x in free+contracted)-energy[i],100)-beta/2,F(-1,6)][p]
                    z+=nh*F(y[M],len(reps))*ways*factorial(p)*w/mult(free)/prod(q[j]for j in contracted)
                    counts[d,p]+=1
    return z,counts
table=np.dtype([('k','<u8'),('freq','<i4'),('eps','<i4'),('v','<i8')])
legacy=np.dtype([('h','8u1'),('rate','<i4'),('orb','<i4'),('v','7<f8')])
G=1<<46
def selected(a,n,y):
    picks=set()
    for neg in [False,True]:
        pos=np.flatnonzero(((a['freq']<72000)==neg)&(a['v']!=0))
        vals=np.abs(a['v'][pos])
        picks.update(int(pos[v]) for v in (0,-1,np.argmax(vals),len(pos)//2))
    out=[]
    for row in sorted(picks):
        k,f,err,X=map(int,a[row])
        h=recover(k,n);assert h==min(orbit(h))and sum(q[i]for i in h)*500==f
        y0,hits=rank(h,y)
        sq=(y0*G/10**8)**2*mult(h)/prod(q[i]for i in h)/len(orbit(h))*500/f
        lo,hi=(X-err,X+err)if y0>=0 else (-X-err,-X+err)
        assert hi>=0 and max(0,lo)**2<=sq<=hi**2
        out.append([h.hex(),X,err,[[d,p,j]for (d,p),j in sorted(hits.items())]])
    return out
def overlap(a,n):
    raw=Counter()
    at=0
    for st in range(0,len(a),200000):
        b=a[st:st+200000]
        # Exact integers in 15-bit limbs. Every partial bin stays below 2^48.
        def norm(x):
            x=np.abs(x.astype('i8'))
            assert max(x,default=0)<1<<59
            u=[(x>>(15*k))&32767 for k in range(4)]
            for i in range(4):
                for j in range(i+1):
                    for t,w in enumerate(np.bincount(idx,u[i]*u[j])):
                        if w:raw[t,label]+=(int(w)<<(15*(i+j)))*(1+(i!=j))
        idx=(b['freq']-1487*n)//4500
        assert np.all(b['freq']==1487*n+4500*idx) and not (idx%2).any()
        for label in ('v','eps'):norm(b[label])
        for t,w in enumerate(np.bincount(idx)):
            raw[t,'count']+=int(w)
    if n in (7,8):
        with (lag/f'rows{n}.bin').open('rb')as f:
            for block in iter(lambda:f.read(72*100000),b''):
                t=np.frombuffer(block,legacy)
                k=np.zeros(len(t),dtype=np.uint64)
                for i in range(n-1):k=k*128+t['h'][:,i]
                stop=int(np.searchsorted(a['k'],k[-1],'right'))
                if stop==at:continue
                z=a[at:stop];index=np.searchsorted(k,z['k'])
                assert np.array_equal(k[index],z['k'])
                assert np.array_equal(t['rate'][index],z['freq'])
                old=(t['v'][index][:,[0,2]]*G).astype('i8')
                j=(z['freq']-1487*n)//4500
                for u,v,(r,w) in zip(j.tolist(),z['v'].tolist(),old.tolist()):
                    raw[u,'rc']+=v*r
                    raw[u,'wc']+=v*w
                at=stop
            assert at==len(a)
    return [[j,*[raw[j,t] for t in ('v','eps','count','rc','wc')]]for j in range(0,9*n+1,2)if raw[j,'count']]
def run():
    y={bytes.fromhex(h):v for h,v in read('trial').items()}
    assert len(y)==15000 and min(map(len,y))==7 and max(map(len,y))==8
    assert all(len(h) in (7,8)and abs(v)<2**54 and mom(h)==(0,0,0) and h==min(orbit(h))for h,v in y.items())
    o=read('overlap')
    results={}
    b,eta=F('43.27802432937124'),F('.632310375')
    alpha=(1-eta)*144/b-1
    err2=F()
    chk=json.loads((src/'checked.json').read_bytes())
    for n in (7,8,3,4,5,6,9,10):
        a=np.memmap(base/f'rank{n}.bin',mode='r',dtype=table)
        c=selected(a,n,y)if n in (7,8)else []
        rows=overlap(a,n)
        assert o['stats'][str(n)]==rows
        tot=F()
        for j,val,er,num,rc,wc in rows:
            t=n*m+9*j
            d=t-144+alpha*t*(t>144)
            tot+=F(val,G**2)*t/d
            err2+=F(er,G**2)
        ref=F(chk['summary']['rates'][str(n)])
        assert 0<=ref-tot<F(1,10**19)
        results[str(n)]=dict(inverse_cases=c,nrows=len(a),exact_diagonal=str(tot))
        print(n,len(a),len(c),float(tot),flush=True)
        del a
    assert err2<=F(chk['summary']['radius'])**2
    return dict(grades=results,err2=str(err2))
if __name__=='__main__':
    assert __debug__
    r=run()
    p=here/'sparse.json'
    if '--store' in sys.argv:
        with p.open('x')as f:json.dump(r,f,indent=1);f.write('\n')
    else:assert r==json.loads(p.read_bytes())
