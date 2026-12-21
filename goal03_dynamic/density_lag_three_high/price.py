"""Carry both newly evaluated feedback columns through the same exact two-piece D5 split."""
from pull import *
from tail import frame_prices,shift5
def merged(E):
    V=np.load(tmp/(code(E)+'_D4.npz'))
    ids=V['tag'];Y=V['W'].copy()
    n,lam,w=metrics(ids,z0(E))
    table=np.load(tmp/('highlow'+code(E)+'.npz'))
    for k in table.files:Y[n==int(k[0])]+=table[k]
    return ids,Y
def compare_late(E,api,ops,N,ids,V):
    tag,Y=shift5(api,ops,(z0(E),),decode(ids),V)
    table=frame_prices(E,N,ids,V,tag,Y)
    return {k:direct(*key(k.replace('-','/')),v).tolist()for k,v in table.items()}
def charge_middle(E,N,H,V,costs):
    rows={}
    for A in sorted(set(tuple(i for i,r in e if not r)for e,T,b,w in schedules(E)if b)):
        tags,B=post_frame(E,A,H,V,N)
        values=norms5(A,tags,B)
        rows.update(price(A,(costs@np.sqrt(values))**2))
    return rows
def combine():
    N=Time(18);ops=spans_array((),raw())
    costs=np.asarray(json.loads((local/'middle5.json').read_bytes())['op'])
    states=defaultdict(list);ms={};late={}
    with native()as api:
        for E in selected():
            ids,W=merged(E);H=digest(ids,5)
            V=N.integrate(ids,W)
            print('fields',code(E),flush=True)
            for i,t in compute(E,V,H,N).items():states[i].append(t)
            late.update(compare_late(E,api,ops,N,ids,V))
            print('late',code(E),flush=True)
            ms.update(charge_middle(E,N,H,V,costs))
            print('middle',code(E),flush=True)
    matrix=[];counts={}
    for i in f.root:
        a,b=zip(*states[i])
        keys,inv=np.unique(np.concatenate(a),return_inverse=True)
        coefs=np.bincount(inv,weights=np.concatenate(b))
        s=gram(i,keys,coefs)
        counts[f.abc[i]]=np.sqrt(s).tolist()
        matrix.append(charge(s[:,None],i))
    terms=dict(end=fees(matrix),latest=aggregate(late,lambda _:True),middle=aggregate(ms,lambda _:True))
    net=sum(np.array(v['matrix'])for v in terms.values())
    net[:,3]/=3.
    print('joint',fees(net),flush=True)
    return dict(endpoint=counts,parts=terms,all=fees(net))
if __name__=='__main__':
    data=combine()
    p=stage/'response.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for k,v in data['parts'].items():np.testing.assert_allclose(v['matrix'],old['parts'][k]['matrix'],rtol=2e-7,atol=1e-9)
