"""Expand grouped kernels back to all 2784 histories, verify Gaussian traces by walks."""
from grouped import *

def trace_check(k,others):
    # The Fourier matrix with entries Axy=V_y/4 on allowed steps is similar
    # to the symmetric whitened matrix, hence has the same power traces.
    w=Counter(min(i,neg(i)) for i in others)
    vv={i:Q(i)*(1+w[min(i,neg(i))]) for i in modes-{zero}}
    masses=[F()]*4
    for z in vv:
        curr={z:F(1)}
        for n in range(1,7):
            nxt=Counter()
            for x,v in curr.items():
                for d in (k,neg(k)):
                    y=total((x,d))
                    if y in vv:nxt[y]+=v*vv[y]/4
            curr=nxt
            if n%2==0:masses[n//2]+=nxt[z]
    # Cumulant recurrence M(t)=exp(sum_{h>=1} 2^(2h-1) tr A^(2h) t^(2h)/(2h)).
    m=[F(1)]
    for j in range(1,4):
        m.append(sum(m[j-v]*2**(2*v-1)*masses[v] for v in range(1,j+1))/(2*j))
    raw=[v*4**i*factorial(i)**2 for i,v in enumerate(m)]
    assert raw==tilt(k,tuple((i,F(2*n)) for i,n in w.items()))[0]

def check():
    stat,lag=basis_table(True)
    assert len(stat)==3 and len(lag)==114
    full,_=table()
    prior=parts(full)
    assert len(prior)==2784
    result=defaultdict(Counter)
    for (kind,j,label),tab in lag.items():
        k,=[b for b,t in label if t==-3]
        spectators=tuple((b,t) for b,t in label if t!=-3)
        for p,r,d in pairs(k):
            tag=canonical(spectators+((p,-1),(r,-1)))
            result[kind,j,tag].update(tab[d])
    result={k:dict((z,t) for z,t in row.items() if t) for k,row in result.items() if any(row.values())}
    assert result==prior
    for k in legs[:3]:
        rest=list(legs);rest.remove(k)
        for i in range(4):trace_check(k,rest[:i])
    # Compare every static coefficient after signed aggregation as well.
    billing=defaultdict(list)
    for tag,tab in stat.items():
        k,=[b for b,t in tag if t==-3]
        rem=tuple((b,t) for b,t in tag if t!=-3)
        for u,v,d in pairs(k):
            z=canonical(rem+((u,-1),(v,-1)))
            billing[z].append(tab[d])
    old=ph.read('five_zero/measure')['static_details']
    assert len(billing)==len(old)==69
    for row in old:
        l=tuple((tuple(k),-1) for k in row['legs'])
        u,v=map(F,row['combined'])
        check_cross(addall(billing[l]),(u,v))
    return dict(full_histories=len(result),terms=sum(len(v) for v in result.values()),
                compressed=len(lag),traces=36,static_orbits=len(billing))
if __name__=='__main__':
    print(json.dumps(check(),indent=1),flush=True)
    if '--full' in sys.argv:
        import screen
        for tag,fn in [('screen',screen.run),('grouped',final)]:
            assert json.loads(json.dumps(fn()))==ph.read('five_force/'+tag)
            print(tag,'OK',flush=True)
