"""Nonnegative projected variance after exact two-slot cross Grams and pooled triples."""
from grams import *
from functools import lru_cache,cache
from math import prod,isqrt
from fractions import Fraction as F
from collections import Counter
def load(x):return json.loads((here.parent/(x+'.json')).read_bytes())
def up(x):
    s=10**21
    y=-((-x*s)//1)
    return f'{y//s}.{y%s:021d}'
def root(x):
    b=10**32
    y=isqrt(int(x*b*b))
    return F(y+(y*y<x*b*b),b)
def graphs():
    for a,b,c,d in product(range(7),repeat=4):
        if (a+b+c+d)%2:continue
        for i in range(min(a,b)+1):
            n=a+b-2*i
            if n<8 or c+d<n:continue
            s=(c+d-n)//2
            for j in range(min(a-i,c-s)+1):
                k=a-i-j;l=c-s-j;m=b-i-l
                if min(k,l,m)<0:continue
                assert k+m+s==d
                times=prod(fac(t)for t in (a,b,c,d))//prod(fac(t)for t in (i,j,k,l,m,s))
                yield n,times,((a,b,i),(c,d,s)),((a,c,j),(b,d,m)),((a,d,k),(b,c,l))
def contractions(file,cam,tag,exact4=False):
    table=json.loads(gzip.decompress(file.read_bytes()))
    if exact4:tail=json.loads(gzip.decompress((here/(cam+'_r4_'+tag+'.gz')).read_bytes()))
    Q={}
    for d in range(7):
        y,w=table['trace'][str(d)]
        den=fac(d)*M.ff**2
        assert d*y==sum(w)
        assert M.out(F(y,M.ff**2))==load('density_history_schmidt/checked')[cam][tag]['ranks'][str(d)]
        Q[d,0]={0:F(y,den)}
        if d:
            Q[d,1]={1024*i+32*j+k:F(t,d*den)for (i,j,k),t in zip(M.K,w)if t}
        if d>=2:
            Q[d,2]={int(k):root(F(t))/(den*comb(d,2))for k,t in table['self2'][str(d)].items()}
            assert sum(table['self2'][str(d)].values())==table['cross'][0][d][d]
    @cache
    def cc(a,b,j):
        den=fac(a)*fac(b)*comb(a,j)*comb(b,j)*M.ff**4
        if j==2:
            x=[F(A[a][b],den)for A in table['cross']]
        elif j==3:
            return F(table['pooled'][a][b],96*den)
        elif j>=4 and exact4:
            x=[F(A[j-4][a][b],den)for A in tail]
        else:
            A=Q[a,j if j<2 else a-j]
            B=Q[b,j if j<2 else b-j]
            x=[sum(z*B.get(transform(k,i),0)for k,z in A.items())for i in range(48)]
        assert len(x)==48 and min(x)>=0
        return x
    return cc
def budget(cam,tag,exact4=False):
    c=contractions(here/(cam+'_'+tag+'.gz'),cam,tag,exact4)
    src=load('density_hist_energy/rotated')[cam][tag]['by_degree']
    out=Counter()
    def mean(a):
        return a if isinstance(a,F)else sum(a,F())/48
    for n,t,h,x,y in graphs():
        u,v=(c(*z)[0]for z in h)
        local=[u*v]*48;extra=[]
        for pair in (x,y):
            a,b=(c(*z)for z in pair)
            if 3 in (pair[0][2],pair[1][2]):
                extra.append(root(mean(a)*mean(b)))
            else:
                local=[min(q,i*j)for q,i,j in zip(local,a,b)]
        out[n]+=t*min([sum(map(root,local),F())/48]+extra)
    rows=load('density_hist_eight/'+cam)[tag]
    low=Counter();signed=Counter()
    for h,n,v,e,a in rows:
        h=bytes.fromhex(h);w=F(16*M.fact(h),10**36*n)
        low[len(h)]+=w*a*a
        signed[len(h)]+=w*(abs(v)+e)**2
    high={};old={};new={}
    for n in range(8,13):
        old[n]=16*F(src[n])
        new[n]=16*out[n]
        high[n]=min(old[n],new[n])-low[n]
        assert high[n]>0
    return dict(old=list(map(up,old.values())),raw=list(map(up,new.values())),low=[up(low[n])for n in range(8,13)],
                high=list(map(up,high.values())),high_total=up(sum(high.values())),
                low_signed=up(sum(signed[n]for n in range(8,13))))
def record(data,exact4=False):
    p=here/('checked4.json'if exact4 else 'checked.json')
    if p.exists():assert data==json.loads(p.read_bytes())
    else:
        with p.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
if __name__=='__main__':
    data={}
    exact4='--exact4'in sys.argv
    for cam in 'AB':
        data[cam]={}
        for tag in ('plus','minus'):
            x=budget(cam,tag,exact4)
            print(cam,tag,[sum(map(float,x[k]))for k in ('old','raw','low','high')],flush=True)
            data[cam][tag]=x
    record(data,exact4)
