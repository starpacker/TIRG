"""Count labelled eight-to-six transfers by fixed words, independent of the trial."""
from pathlib import Path
import sys,json
from collections import Counter
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from density_eight_low import counts as low
q=low.q

def terms_table(g):
    B=np.zeros((7,37,37,37),np.int64)
    B[0,18,18,18]=1
    groups={}
    info={}
    for C in low.cycles(g):
        for i in C:groups[i]=C[0]
        d=len(C)
        p=tuple(map(sum,zip(*(q.X[i]for i in C))))
        info[C[0]]=d,sum(q.w[i]for i in C)
        if d>6:continue
        A=tuple(slice(max(0,x),min(37,37+x))for x in p)
        Y=tuple(slice(max(0,-x),min(37,37-x))for x in p)
        for n in range(d,7):B[(n,*A)]+=B[(n-d,*Y)]
    T=Counter()
    for n,i,j,k in zip(*B.nonzero()):
        p=(i-18)+64*(j-18)+4096*(k-18)
        T[int(n),int(p)]=int(B[n,i,j,k])
    return T,groups,info

def words(n):
    seen=set()
    result={}
    raw=0
    for p in ([0]if n==2 else q.w):
        for A,_ in q.replacement(p,n):
            raw+=1
            if A in seen:continue
            orb={bytes(sorted(A.translate(g)))for g in q.trans}
            assert not (seen & orb)
            result[A]=len(orb)
            seen.update(orb)
    assert len(seen)==raw==sum(result.values())
    return result

def run():
    A=[words(n)for n in (2,3)]
    paths=[0,0]
    identity=None
    for g in q.trans:
        T,G,I=terms_table(g[:123])
        z=[sum(mult*low.terms(a,T,G,I)for a,mult in L.items())for L in A]
        for i,b in enumerate(z):paths[i]+=b
        if g[:123]==bytes(range(123)):
            assert [T[n,0]for n in range(7)]==[1,1,62,1178,25491,467909,7649598]
            identity=z
    assert identity and len(q.trans)==48 and all(v%48==0 for v in paths)
    visits=[v//48 for v in paths]
    return dict(deletion_orbits=list(map(len,A)),deletion_words=[sum(L.values())for L in A],
        identity=identity,paths=visits,rows=31142228,outputs=165966,tests=31142228*84)
if __name__=='__main__':
    result=run()
    print(json.dumps(result,indent=1))
    dest=here/'counts.json'
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as fp:json.dump(result,fp,indent=1);fp.write('\n')
    else:assert result==json.loads(dest.read_bytes())
