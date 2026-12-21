"""Integrate complete post-D4 levels from the sixth chaos including physical cross terms."""
from merge import *
def collect(w,s):
    def table(k):return json.loads((w/(s+'6'+k+'.json')).read_bytes())
    d={k:table(k)for k in ('low','middle','high','meta')}
    t=d['meta']
    gram=np.array(t.pop('gram'))
    t['diag']=gram.diagonal().tolist()
    np.testing.assert_allclose(np.sqrt(np.diag(gram))@np.tile(f.Nodes(10).w,3),t['integral'])
    return d
def balance(d,s):
    low=d['low'];mid=d['middle'];hi=d['high'];meta=d['meta']
    assert np.isclose(np.sqrt(meta['diag'])@np.tile(f.Nodes(10).w,3),meta['integral'])
    old=json.loads((dest/'checked.json').read_bytes())['rows'][s]['joint']
    A=np.pad(old,((0,1),(0,0)))
    np.testing.assert_allclose(A[:6],low['old'],rtol=1e-7,atol=1e-12)
    high={k:np.sum(v,axis=0)for k,v in hi['gram'].items()}
    assert np.allclose(hi['n8'],high['833'])and np.allclose(hi['n7'],high['722'])
    np.testing.assert_allclose(hi['joint7'],high['722']+2*high['723']+A[7])
    B=np.vstack([low['add'],mid['add'],hi['n7'],hi['n8']])
    C=np.vstack([low['joint'],mid['joint'],hi['joint7'],hi['n8']])
    assert np.min((A,B,C))>=0 and np.max(np.abs(C-A-B)-2*np.sqrt(A*B))<1e-10
    return dict(old=A,six=B,joint=C)
def remainder(s):
    folder0=owner.parent/'density_reflect_high'
    singlet=json.loads((folder0/'shape.json').read_bytes())['terms'][s]
    extra=json.loads((folder0/'expanded.json').read_bytes())['terms']
    direct=np.array(singlet['singlet'])
    for t in parts(s)[1:]:
        direct+=np.array(extra[t]['matrix'])+np.array(extra[t]['contacts'])
    return direct
def price(E):
    G=[]
    for i in f.root:
        X=E.get(f.abc[i],np.zeros((9,30)))
        d=sum(direct(i,(),k,X[:,k*10:k*10+10])for k in range(3))
        d[3]/=3
        G.append(np.minimum(d,charge(np.pad(X,((0,0),(0,10))),i)))
    return fees(np.array(G))
def prices(data):
    D={s:balance(d,s)for s,d in data.items()}
    out={k:price({s:v[k]for s,v in D.items()})for k in ('old','six','joint')}
    prior=json.loads((dest/'checked.json').read_bytes())['budgets']['joint']
    np.testing.assert_allclose(prior['matrix'],out['old']['matrix'])
    extra={s:remainder(s)[:,1:].sum(axis=1)for s in D}
    out['seven_nine']=price({s:t**2 for s,t in extra.items()})
    combined={s:(np.sqrt(np.pad(v['joint'],((0,3),(0,0))))+extra[s])**2 for s,v in D.items()}
    out['all']=price(combined)
    for k,v in out.items():print(k,v['total'],v['fees'],flush=True)
    return out
def make(w):
    d={s:collect(w,s)for s in 'ad'}
    return dict(rows=d,budgets=prices(d))
if __name__=='__main__':
    if len(sys.argv)>1:
        t=make(Path(sys.argv[1]))
        if '--store'in sys.argv:
            with (owner/'checked.json').open('x')as g:json.dump(t,g,separators=(',',':'));g.write('\n')
    else:
        t=json.loads((owner/'checked.json').read_bytes())
        for k,v in prices(t['rows']).items():
            np.testing.assert_allclose(v['matrix'],t['budgets'][k]['matrix'],rtol=1e-8)
