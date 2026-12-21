"""Check a subset of split/unsplit cross entries in every extended group."""
from pathlib import Path
import sys
from collections import defaultdict,Counter
from math import prod,factorial as fac
import json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_five_audit'))
import direct_gram as d
def run():
    rows=d.data('density_peak/matrices')
    count=terms=changes=cross=0
    ranks=set()
    for j,row in enumerate(rows):
        i,e=row['early']
        o=row['cols']
        idx=next(l for l,k in enumerate(o)if not k[0])
        assert o[idx:]==[[0,0,x,0]for x in range(7)]
        G=d.rot_set(i,e)
        left=list(d.Q)
        for a in [i,*e]:left.remove(a)
        terminal=[d.m[a]for a in left]
        # Select one old column with minimal input support, with preference
        # for a collapsed contact. Cycle the uniform orders including j=0.
        l=min(range(idx),key=lambda k:(not o[k][3],len(d.pairs(*o[k][:2])),abs(o[k][2]-3)))
        r0=j%7
        cols=[l,idx+r0,idx+(r0+3)%7]
        ranks.update(t-idx for t in cols[1:])
        M=defaultdict(Counter)
        for index in cols:
            if index>=idx:
                w=d.c.enc(terminal+[d.zero]*(index-idx))
                words=[w]
            else:words=d.inputs(i,e,o[index])
            for w in words:
                for z,val in d.r.defect(w).items():M[z][index]+=val
        d.r.defect.cache_clear()
        E=Counter()
        for word,y in M.items():
            terms+=1
            images=[bytes(sorted(word.translate(g)))for g in G]
            z=Counter()
            for v in images:
                if v in M:z.update(M[v])
            a=len(set(images))
            mult=prod(fac(x)for x in Counter(word).values())
            denom=a*prod(d.q(d.c.X[u])for u in word)
            fee=a*((10**68*mult*1000**len(word)+denom-1)//denom)
            for m,x in y.items():
                for n,s in z.items():
                    if n<=m:E[len(word),m,n]+=fee*x*s
        raw={(q,m,n):z for q,m,n,z in row['lower']if m in cols and n in cols}
        calc={tag:val*row['grid']//(10**68*d.c.B**2*len(G))for tag,val in E.items()if val}
        assert raw==calc
        count+=len(raw)
        changes+=sum(m>=idx for q,m,n in raw)
        cross+=sum(m>=idx and n<idx for q,m,n in raw)
    assert ranks==set(range(7)) and cross
    return dict(entries=count,new_entries=changes,old_new=cross,groups=len(rows),words=terms)
if __name__=='__main__':print(json.dumps(run(),indent=1))
