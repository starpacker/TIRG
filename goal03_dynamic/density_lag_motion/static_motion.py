from same import *
def body():
    buf=gzip.decompress((folder/'same.gz').read_bytes())
    n,=struct.unpack_from('<I',buf)
    raw=buf[4:4+n]
    b=json.loads(buf[4+n:])
    return raw,b
def stat():
    raw,b=body()
    keys,mass=basis()
    assert len(raw)==32*len(keys)
    low=Counter()
    for i,(H,n)in enumerate(zip(keys,mass)):
        lo,hi=[int.from_bytes(raw[32*i+j:32*i+j+16],'little',signed=True)for j in (0,16)]
        assert lo<=hi
        if not H:
            const=[F(t,rr.S**2)for t in (lo,hi)]
            continue
        L=max(-lo,hi)
        p=prod(fac(j)for j in Counter(H).values())
        cost=F(L*L*p*500**len(H),rr.S**4*n*prod(rr.c.q[j]for j in H))
        low[len(H)]+=ceil(cost*10**32)
    g={j:F(low[j],10**32)for j in range(1,7)}
    high={}
    for a,y in [('F','G'),('G','F')]:
        high[a]=mixed(mainbins(a),unpack(b[y]['pack']),7)[1]
    for j in range(7,11):g[j]=sum(old.sq(high[x][j])for x in 'FG')**2
    q=old.sigma*old.sq(sum(g.values()))
    return dict(mean=[old.fmt(const[0],False),old.fmt(const[1])],
        by={j:old.fmt(x) for j,x in g.items()},high={a:[old.fmt(t)for t in x.values()]for a,x in high.items()},spread=old.fmt(q))
if __name__=='__main__':print(stat())
