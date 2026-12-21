"""Probe invariance, normalization and all signatures without the large archives."""
from early5 import *
def cut_same(T,b,j,root):
    # Freeze all fields after applying D4, at lag lambda0=139.31 and any later Wick signs.
    N=f.Nodes(20)
    lam=139.31
    net=[]
    for n in range(7):
        # Direct y,t4 integration, versus OU end and the two D5 ranges,
        # with elapsed test h^(n+1) retained as factors except for powers in time.
        def U(x):
            return f.h*x*np.sum(N.w*np.exp(-f.h*lam*x*(1-N.u))*(x*N.u)**n)
        total=end=after=before=0.
        def cases():
            for mask in range(4):
                folds=root[:j]+root[j+1:]
                if b>root[j][1]:
                    delta=sum((1-2*((mask>>l)&1))*f.q(i)for l,(i,t)in enumerate(folds)if t==b)
                    yield lam+delta
                else:yield lam
        for rate in cases():
            total=end=after=before=0.
            for a,d in [(0,b),(b,T)]:
                if d<=a or a<root[j][1]:continue
                for y,w0 in zip(a+(d-a)*N.u,(d-a)*N.w):
                    c=max(y,b)
                    x=c+(T-c)*N.u
                    v=w0*np.exp(-f.h*sum(f.q(t)*max(0.,y-u)for t,u in root))
                    direct=(N.w@((T-x)**n))*(T-c)
                    m=U(T-c)
                    total+=v*direct
                    end+=v/f.h*np.exp(-f.h*rate*(c-y))*m
                    after+=v*lam*(T-c)*sum(w*U(T-t)for t,w in zip(x,N.w))
                    before+=v*m*rate*(c-y)*(N.w@np.exp(-f.h*rate*(c-y)*N.u))
            net.append(abs(total-end-after-before)/max(1.,abs(total)))
    return max(net)
def invariance():
    cases=set()
    for E in selected():
        for root,T,b,w in schedules(E):
            for j,(i,r)in enumerate(root):
                cases.add((T,b,j,root))
    errs=[cut_same(*t)for t in sorted(cases)]
    print(len(cases),max(errs))
    assert max(errs)<2e-13
def test1():
    tab=json.loads((local/'input.json').read_bytes())
    coef=json.loads((local/'correlations.json').read_bytes())
    assert len(tab['ddc']['rows'])==18 and len(tab['dac']['rows'])==27
    for k,v in tab.items():
        for name,t in v['rows'].items():
            np.testing.assert_allclose(t[3],json.loads((top/'scale.json').read_bytes())[k]['norms'][name],rtol=1e-7,atol=3e-11)
        assert v['error4']<1e-10 and coef[k]['max_old_difference']<1e-10
    old=json.loads((local/'arrival.json').read_bytes())
    new=json.loads((local/'all_mark.json').read_bytes())
    mat=[]
    for i in f.root:
        y=np.array(new['merged'][f.abc[i]])
        np.testing.assert_allclose(y[:4],old['merged'][f.abc[i]]['D4'],rtol=2e-7,atol=1e-10)
        mat.append(charge(y[:,None]**2,i))
    np.testing.assert_allclose(fees(mat)['matrix'],new['joint']['matrix'],rtol=1e-10,atol=1e-13)
    high=json.loads((local/'latest5.json').read_bytes())
    for k,t in high['rows'].items():
        y=direct(*key(k.replace('-','/')),np.array(t['kernel']))
        np.testing.assert_allclose(y,t['full'],rtol=1e-10,atol=1e-12)
    mid=json.loads((local/'middle5.json').read_bytes())
    rates=np.asarray(mid['op'])
    allrows={}
    for k,t in mid['prices'].items():
        A=tuple(f.root['acd'.index(c)]for c in k)
        W=price(A,(rates@np.sqrt(t['norms']))**2)
        for tag,m in W.items():np.testing.assert_allclose(m,t['price'][tag],rtol=1e-9)
        allrows.update(W)
    np.testing.assert_allclose(aggregate(allrows,lambda _:True)['matrix'],mid['all']['matrix'])
    combined=[np.asarray(p['matrix'])for p in [new['joint'],high['report']['full'],mid['all']]]
    W=sum(combined)
    W[:,3]=combined[0][:,3]
    val=fees(W)
    print('joint',val,flush=True)
    return val
if __name__=='__main__':
    v=test1()
    if '--time'in sys.argv:invariance()
    dest=local/'combined.json'
    if '--store'in sys.argv:
        with dest.open('x')as g:json.dump(v,g,indent=1);g.write('\n')
    else:
        old=json.loads(dest.read_bytes())
        np.testing.assert_allclose(v['fees'],old['fees'],rtol=1e-8)
