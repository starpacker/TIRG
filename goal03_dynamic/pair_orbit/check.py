"""Conditional orbit Cauchy and Hölder for the two-drift history kernel."""
from shell import shell,F,up,prod,out,json,cache,lag,load,Q
from collections import Counter,defaultdict
from itertools import permutations,product
assert __debug__

def directions():
    for p in permutations(range(3)):
        for v in product((-1,1),repeat=3):
            def axis(i):
                w=tuple(v[j]*i[p[j]] for j in range(3))
                return min(w,tuple(-x for x in w))
            yield {a:axis(z) for a,z in zip('acdvz',[(1,0,0),(1,2,0),(-1,-1,0),(0,1,0),(0,0,1)])}

def group(x,name):
    return tuple(x[i] for i in name)

@cache
def blocks(part):
    d=defaultdict(list)
    for x in directions():d[group(x,part)].append(x)
    return list(d.values())

@cache
def ratio(part,rev,key):
    maxrat=F(1)
    for block in blocks(part):
        a=Counter(group(x,rev) for x in block)
        b=Counter(group(x,key) for x in block)
        ab=Counter((group(x,rev),group(x,key)) for x in block)
        maxrat=max(maxrat,max(F(v*len(block),a[i]*b[j]) for (i,j),v in ab.items()))
    return maxrat

@cache
def mult(part,key):
    ms=set()
    for block in blocks(part):
        g=Counter(group(x,key) for x in block)
        assert len(set(g.values()))==1
        ms.add(2*len(g))
    assert len(ms)==1
    return ms.pop()

matrix={}
slopes={F(v['max_lag']):v['J_slope'] for v in load('grad_y_ext/slopes')}
@cache
def field(k,m,d,p):
    w=4 if p==6 else 3
    vals=[F(v) for v in lag.M[str(k)][str(p)][:w+1]]
    if m>2:
        vals=[min(q,shell(k,m,p,j,d)) for j,q in enumerate(vals)]
        matrix[f'{k}-{m}-{d}-{p}']=[out(v) for v in vals]
    return vals

@cache
def branch(groups):
    rev,key,c,*r=groups
    is4=bool(r)
    if key[0]=='gradient':
        assert is4
        p,w,q=6,3,6
        h=F(key[2],250)
        root=up(lag.values(*rev)[2,3],F(1,2))*12*h*F(slopes[h][str(lag.labels[key[1]])]['slope'])
    else:
        p=8 if is4 else 6
        w=3 if is4 else 4
        q=4 if is4 else 3
        assert rev[0]=='rev' and key[0]==('fwd' if is4 else 'force1')
        root=up(lag.values(*rev)[2,4],F(1,2))*up(lag.values(*key)[q,1],F(1,q))
    costs=[]
    for part in ('','a','d','c','v','z','av'):
        post=up(ratio(part,rev[1],key[1]),F(1,4 if is4 else 3))
        m=mult(part,c[1])
        k=lag.labels[c[1]]
        v=up(Q(w,field(k,m,1,p),c[2]),F(1,p))
        n=0
        if is4:
            z=r[0]
            n=mult(part,z[1])
            post*=up(ratio(part,rev[1],z[1]),F(1,4))
            v*=up(Q(w,field(lag.labels[z[1]],n,2,p),z[2]),F(1,p))
        costs.append((root*post*v,part,c[1],m,n))
    return min(costs)

def run():
    prior=load('joint/lag')
    baseline=load('balance/prices')['pairs']
    rows=load('collapse/two')['rows']
    variation=load('collapse/account')['moved']['rows']
    charges=[]
    tally=defaultdict(lambda:[F(),F()])
    for i,(row,mov,old) in enumerate(zip(rows,variation,prior['rows'],strict=True)):
        a,b=row['pair']
        x=row['x']+1
        lag_t=x-row['t']-int(row['kind']=='t_high')
        rem=[('field','acd'[k],lag_t if d<0 else x-d) for k,d in row['rem']]
        rev=('rev',a,x)
        opts=[(rev,('fwd',b,lag_t),*v) for v in permutations(rem)]
        for j,(_,d) in enumerate(row['rem']):
            if d==-1:
                opts.append((rev,('force1',b+rem[j][1],lag_t),rem[1-j]))
        trial,choice=min((branch(g),g) for g in opts)
        grad=min(branch((rev,('gradient',b,lag_t),*v)) for v in permutations(rem))
        price_d=min(trial[0],F(baseline[i]['drift']))
        price_g=min(grad[0],F(baseline[i]['gradient']))
        new=price_d*F(mov['variation'])
        earlier=F(old['cost'])
        price=min(earlier,new)
        key=old['groups'][1][0]
        tally[key][0]+=earlier
        tally[key][1]+=price
        charges.append(dict(cost=out(price),groups=choice if trial[0]==price_d else [],partition=trial[1:],
                     drift=out(price_d),gradient=out(price_g),grad_partition=grad[1:] if grad[0]==price_g else []))
    drift=sum(F(x['cost']) for x in charges)
    return dict(drift=out(drift),prior=prior['drift'],count=sum(bool(x['groups']) for x in charges),
                gradient=out(sum(F(z['gradient'])*F(v['variation']) for z,v in zip(charges,variation,strict=True))),
                by_old={k:list(map(out,v)) for k,v in tally.items()},
                fields=matrix,rows=charges)

if __name__=='__main__': print(json.dumps(run(),indent=1))
