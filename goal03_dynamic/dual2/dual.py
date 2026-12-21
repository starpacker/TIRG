"""Annihilator certificate for all polynomial third forms with full degree <= 6.

Dual multipliers are optional LS proposals. Only the exact back substitution, input
intervals and a norm bound enter the proof. Standard library suffices to verify.
"""
from collections import Counter,defaultdict
from pathlib import Path
from functools import lru_cache
from itertools import product,permutations,combinations
from math import prod,factorial,isqrt
from fractions import Fraction as F
import sys,gzip,json,os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
assert __debug__
here=Path(__file__).resolve().parent
ball=tuple(i for i in product(range(-3,4),repeat=3) if sum(y*y for y in i)<=9)
idof={w:i for i,w in enumerate(ball)}
zero=idof[0,0,0]
Q=tuple(2974+9000*sum(y*y for y in i) for i in ball)
assert zero==61
rot=tuple(tuple(idof[tuple(v[t]*s[j] for j,t in enumerate(w))] for v in ball)
     for s in product((1,-1),repeat=3) for w in permutations(range(3)))
assert len(set(rot))==48
unit=48*10**32
src={tuple(w):{i:(a,b) for i,a,b in by}
     for w,by in json.loads(gzip.decompress((here/'source.json.gz').read_bytes()))}
joint='--joint' in sys.argv
if joint:
    src.update({tuple(w):{i:(a,b) for i,a,b in by}
                for w,by in json.loads(gzip.decompress((here/'seven.json.gz').read_bytes()))})
weightfile=here/('joint_witness.json.gz' if joint else 'witness.json.gz')


@lru_cache(120000)
def canon(w):
    z=None
    mats=[]
    for g in rot:
        r=tuple(sorted(g[i] for i in w))
        if z is None or r<z:
            z=r
            mats=[g]
        elif r==z:
            mats.append(g)
    return z,mats


@lru_cache(None)
def info(w):
    c=Counter(w)
    mass=sum(Q[i] for i in w)
    mult=48//len(canon(w)[1])
    h=F(mult*prod(factorial(n) for n in c.values())*1000**len(w),prod(Q[i] for i in w))
    weights={i:h*F(Q[i],1000*n) for i,n in c.items()}
    return c,mass,weights


@lru_cache(None)
def merge(triple):
    t=idof.get(tuple(sum(ball[i][j] for i in triple) for j in range(3)))
    m=prod(factorial(n) for n in Counter(triple).values())
    return t,m


def row(w):
    # Row of 288 times the cubic contraction. Nine-leg rows use a 72000
    # multiplier shared by the quadratic and cubic contractions.
    # All possible inputs included, not just those with a nonzero source.
    output=w+(zero,zero)
    assert (len(w)==8 or (len(w)==7 and joint)) and w.count(zero)>=len(w)-6
    d=defaultdict(Counter)
    for triple in set(combinations(sorted(output),3)):
        i,m=merge(triple)
        if i is None:
            continue
        M=list(output)
        for t in triple:
            M.remove(t)
        M.append(i)
        key,maps=canon(tuple(sorted(M)))
        assert key==w or key.count(zero)>w.count(zero)
        factor=72000 if len(w)==7 else 288
        per=factor//(m*len(maps))
        assert per*m*len(maps)==factor
        for g in maps:
            d[key][g[i]]-=per
    if len(w)==7:
        for pair in set(combinations(sorted(output),2)):
            i,m=merge(pair)
            if i is None:
                continue
            M=list(output)
            for t in pair:
                M.remove(t)
            M.append(i)
            key,maps=canon(tuple(sorted(M)))
            assert len(key)==8 and key.count(zero)>w.count(zero)
            dot=sum(x*y for x,y in zip(ball[pair[0]],ball[pair[1]]))
            numerator=288*(103+45*dot)*(2//m)
            assert numerator%len(maps)==0
            for g in maps:
                d[key][g[i]]-=numerator//len(maps)
    return d


def projected(w,by):
    c,total,weights=info(w)
    s=sum(c[i]*by.get(i,0) for i in c)
    return {i:total*by.get(i,0)-Q[i]*s for i in c},total,weights


def objective(words):
    from scipy.sparse import coo_matrix
    import numpy as np
    keys={}
    ii=[]
    jj=[]
    vv=[]
    b=[]
    for t,w in enumerate(words):
        linear=0.
        for a,by in row(w).items():
            z,total,weights=projected(a,by)
            source=src.get(a,{})
            for i,v in z.items():
                if not v:
                    continue
                ii.append(t)
                jj.append(keys.setdefault((a,i),len(keys)))
                vv.append((v/total)/float(weights[i])**.5)
                linear+=sum(source.get(i,(0,0)))*(v/total)/(2*unit)
        b.append(linear)
    A=coo_matrix((vv,(ii,jj)),shape=(len(words),len(keys))).tocsr()
    return A,np.array(b)


def propose():
    # Row closure includes zero-source variables when they can be reached
    # by merging a triple. Only proposals need numerical linear algebra.
    from scipy.sparse.linalg import cg,LinearOperator
    from scipy.sparse import diags
    import numpy as np
    words=set(src)
    for n in range(1,7):
        for w in sorted(x for x in words if x.count(zero)==n and n<len(x)):
            words.update(row(w))
    words=sorted(w for w in words if w.count(zero)<len(w))
    A,b=objective(words)
    d=np.asarray(A.power(2).sum(axis=1)).reshape(-1)
    assert np.min(d)>0
    scales=1/np.sqrt(d)
    A=diags(scales)@A
    y=scales*b
    op=LinearOperator((len(words),)*2,matvec=lambda x:A@(A.T@x))
    sol,status=cg(op,y,rtol=1e-10,maxiter=800)
    val=scales*sol
    val=val/np.max(abs(val))
    data=[[w,round(float(v)*10**22)] for w,v in zip(words,val) if abs(v)>1e-23]
    print('proposal only',A.shape,A.nnz,status,float(np.dot(y,sol))**.5,file=sys.stderr)
    weightfile.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))


def decimal(x,high=False):
    y=x*10**22
    n=-((-y)//1) if high else y//1
    return ('-' if n<0 else '')+str(abs(n)//10**22)+'.'+str(abs(n)%10**22).zfill(22)


def check():
    weights=json.loads(gzip.decompress(weightfile.read_bytes()))
    dual=defaultdict(Counter)
    for w,v in weights:
        w=tuple(w)
        assert isinstance(v,int) and canon(w)[0]==w
        assert all(sum(ball[i][j] for i in w)==0 for j in range(3))
        for a,by in row(w).items():
            for i,n in by.items():
                dual[a][i]+=n*v
    lower=upper=norm=0
    for a,by in dual.items():
        D,total,measure=projected(a,by)
        c=Counter(a)
        assert sum(v*c[i] for i,v in D.items())==0
        anchor=src.get(a,{})
        for i,v in D.items():
            l,u=anchor.get(i,(0,0))
            lower+=min(v*l,v*u)//total
            upper-=-max(v*l,v*u)//total
            normval=F(v*v,total*total)/measure[i]
            norm-=-normval//1
    assert lower>0 and norm>0
    n=isqrt(norm)+1
    assert n*n>=norm
    bound=F(lower,n*unit)
    scope='gamma L2 only. Eight total legs, at least two uniform, after gradients. All J with <=6 total legs.'
    if joint:
        scope='gamma L2 only. Seven/eight total legs, at least one/two uniform, after gradients. All J with <=6 total legs.'
    return dict(scope=scope,
                source_orbits=len(src),witness_terms=len(weights),input_orbits=len(dual),
                non_source_input_orbits=len(set(dual)-set(src)),
                numerator_floor_units=lower,numerator_ceil_units=upper,input_scale=unit,
                dual_norm_ceil=n,projected_L2_lower=decimal(bound))


if __name__=='__main__':
    if '--propose' in sys.argv:
        propose()
    print(json.dumps(check(),indent=2))
