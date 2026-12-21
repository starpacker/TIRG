"""Audit the low-rank pair weight reordering by exact support and absolute row masses."""
from columns import *
from math import ceil
from collections import Counter,defaultdict

def ceiling(x):
    # Positive sums below have fewer than 2,000 terms. Raise to integer units.
    return int(ceil(float(x)*(1+1.e-10)))

def trial(E,A,record):
    N=f.Nodes(10)
    vals=[(c,m,tuple(r))for c,m,r in json.loads((base/code(E)/'vals.json').read_bytes())]
    X,_=assign(E,groups()[E],vals,N)
    B,times,err=before(E,A,N)
    assert checksum(B)==record['B']
    assert len(X)<=26 and len(times)<=9 and B.shape[1]<=30
    routes=defaultdict(list)
    order=tuple(times)
    for key0 in order:
        p,early=key0
        selected=[a for (_,q,e),a in X.items()if (q,e)==key0]
        v=sum(selected)
        y=sum(abs(a)for a in selected)
        assert v.shape==(10,len(vals))
        for act,V,k,ell in each(early,p):
            if tuple(b for b,t in act)!=A:continue
            for j,(i,t)in enumerate(act):
                if ell is not None and t>ell:continue
                s=tuple((b,0 if ell is None else max(0,r-ell))for b,r in act[:j]+act[j+1:])
                shape=f.shape_name(i,s,k)
                routes[shape].append((v,y))
    assert set(routes)==set(record['labels'])
    proof={}
    for shape,terms in sorted(routes.items()):
        merged=sum(abs(v).sum(axis=0)for v,y in terms)
        raw=sum(y.sum(axis=0)for v,y in terms)
        proof[shape]=[len(terms),ceiling(max(merged)),ceiling(max(raw))]
    rowmax=ceiling(abs(B).sum(axis=1).max())
    assert max(abs(t).max()for t in times.values())<.6
    return dict(B_row_l1=rowmax,times_max='.6',tags=proof)

def run():
    records=json.loads((rootp/'columns.json').read_bytes())
    counts=Counter()
    keys=defaultdict(set)
    flags=defaultdict(set)
    # Independent scan at itinerary level. A1 requires a unique earliest marker.
    for T,w,p,e,E,low,g,G in itineraries():
        assert min(t for x,t in e)==0
        if sum(t==0 for x,t in e)==1:
            later=[r for b,r in e if r]
            counts['A1']+=min(later,default=p+1)
        for act,V,k,ell in each(e,p):
            if len(act)!=2:continue
            A=tuple(x for x,t in act)
            tag=paircode(E,A)
            for j,(i,t)in enumerate(act):
                if ell is not None and t>ell:continue
                s=tuple((b,0 if ell is None else max(0,r-ell))for b,r in act[:j]+act[j+1:])
                keys[tag].add(f.shape_name(i,s,k))
                flags[tag].add((p,e))
                counts['A2']+=1
    assert set(keys)==set(records)
    assert counts==Counter(A1=490,A2=800)
    assert len(set().union(*keys.values()))==33
    q={}
    for A in groups():
        if len(A)!=2:continue
        for E in family(A):
            tag=paircode(E,A)
            assert keys[tag]==set(records[tag]['labels']) and len(flags[tag])==records[tag]['terms']
            q[tag]=trial(E,A,records[tag])
    assert set(q)==set(records)
    peak=[max(row[j]for x in q.values()for row in x['tags'].values())for j in range(3)]
    assert peak[0]<=12 and peak[1]<14300 and peak[2]<127000
    b=max(x['B_row_l1']for x in q.values())
    assert b<2600
    return dict(itineraries=dict(counts),max_tags=peak,max_B_row_l1=b,
                measures=['routes','merged_column_l1','raw_column_l1'],sources=q)

if __name__=='__main__':
    out=run()
    if '--store'in sys.argv:
        with (rootp/'reorder.json').open('x')as fh:json.dump(out,fh,indent=1);fh.write('\n')
    if (rootp/'reorder.json').exists():
        assert out==json.loads((rootp/'reorder.json').read_bytes())
    print(json.dumps(out,indent=1))
