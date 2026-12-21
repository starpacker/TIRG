"""Signed Wick defects. Disk partitioning is only by the final orbit."""
from collapse import *
from math import comb,factorial
import pickle,zlib,tempfile
from contextlib import ExitStack
z0=bytes([c.Z])
RATES={q(k):k for k in legs}
fact=10**68
def organize():
    meta=json.loads((here/'packet.json').read_bytes())
    shapes=defaultdict(set)
    for (i,e,j),row in meta['pieces']:
        shapes[i,tuple(a for a,b in e)].update(tuple(k) for k,x,y in row)
    return {k:sorted(v)for k,v in sorted(shapes.items())}
def input_word(early,key):
    i,s=early
    k,d,j,b=key
    a=RATES[k]
    rest=list(legs)
    for z in (i,k,*s):rest.remove(RATES[z])
    for p,r,d0 in pairs(a):
        if d0!=d:continue
        u=rest+[p,r]
        if b:
            assert RATES[b] in rest
            if neg(RATES[b]) not in (p,r):continue
            u.remove(RATES[b])
            u.remove(neg(RATES[b]))
        yield c.enc(u)
def stabilizer(early):
    i,s=early
    fix=[c.id0[RATES[m]]for m in (i,*s)]
    return tuple(g for g in c.trans if all(g[v]==v for v in fix))
def rec(u,grp):
    # Reuse the same signed force replacements at all three Hermite orders.
    t=defaultdict(Counter)
    for a,n in list(Counter(u).items())+[(c.Z,1)]:
        e=int(a==c.Z)
        U=u.replace(bytes([a]),b'',1)
        for nw in range(4):
            for C,x in Counter(bytes(U[j] for j in js) for js in c.combinations(range(len(U)),nw)).items():
                left=U
                for w in C:left=left.replace(bytes([w]),b'',1)
                for l in range(4-nw):
                    for h0 in range(4-nw-l):
                        for s0,y in c.vertex(a,C+z0*l,h0):
                            if not y:continue
                            output=left+s0.replace(z0,b'')
                            v=min(bytes(sorted(output.translate(g))) for g in grp)
                            t[v,s0.count(c.Z)-e-l][e,l]+=n*x*y
    return t
def put(fp,labels,early):
    cols=defaultdict(Counter)
    grp=stabilizer(early)
    for i,key in enumerate(labels):
        k,d,j,b=key
        items=list(input_word(early,key))
        assert items
        if b:assert len(items)==1
        for v in items:
            cols[min(bytes(sorted(v.translate(m)))for m in grp)][i]+=1
    for u,row in cols.items():
        work=[[]for _ in fp]
        for (v,shift),t in rec(u,grp).items():
            for i,n in row.items():
                j=labels[i][2]
                y=n*sum(x*(j if e else 1)*comb(j-e,l)for(e,l),x in t.items()if j>=e+l)
                if y:
                    assert j+shift>=0
                    H=bytes([j+shift])+v
                    work[zlib.crc32(H)%len(fp)].append((H,i,y))
        for f,chunk in zip(fp,work):
            if chunk:pickle.dump(chunk,f,protocol=4)
    return len(cols)
def covariance(early,labels):
    grp=stabilizer(early)
    L=Counter()
    total=0
    with ExitStack() as cm:
        fp=[cm.enter_context(tempfile.TemporaryFile())for _ in range(40)]
        count=put(fp,labels,early)
        for f in fp:
            pickle.dump(None,f)
            f.seek(0)
            work=defaultdict(Counter)
            while True:
                seq=pickle.load(f)
                if seq is None:break
                for v,i,x in seq:work[v][i]+=x
            total+=len(work)
            for H,row in work.items():
                v=H[1:]
                n=len(v)+H[0]
                orbit=len({bytes(sorted(v.translate(g)))for g in grp})
                w=fact*c.mul(v)*factorial(H[0])*500**n
                denom=orbit*prod(c.q[r] for r in v)*c.q[c.Z]**H[0]
                # Gram rounding increases in Loewner order.
                weight=(w+denom-1)//denom
                for i,x in row.items():
                    if x:
                        y=x*weight
                        for j,z in row.items():
                            if z and j<=i:L[n,i,j]+=y*z
    grid0=10**44
    den=fact*c.B**2
    # Return individually truncated entries, with an error less than one unit.
    raw=[[n,i,j,(v*grid0)//den] for (n,i,j),v in sorted(L.items())if v]
    return dict(early=early,stabilizer=len(grp),inputs=count,outputs=total,cols=labels,grid=grid0,lower=raw)
def compute():
    out=[]
    for idx,(a,k) in enumerate(organize().items()):
        t=covariance(a,k)
        out.append(t)
        if '--log' in sys.argv:print(idx,a,t['outputs'],file=sys.stderr,flush=True)
    return out
if __name__=='__main__':print(json.dumps(compute(),separators=(',',':')))
