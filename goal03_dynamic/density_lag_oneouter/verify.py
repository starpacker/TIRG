"""Check the fitted suffix ellipsoids, fixed power pricing and optionally the actual partial kinetic Grams."""
from timed import *
import nodes
def checks(ang=None,rh=None):
    b=json.loads((own/'baseline.json').read_bytes())
    t=json.loads((own/'timecuts.json').read_bytes())
    n=json.loads((own/'nodecheck.json').read_bytes())
    raw=json.loads((own/'capcheck.json').read_bytes())
    for s in 'ad':
        for path0,r in [(b,b['data'][s]),(t,t['data'][s]),(raw,raw['data'][s])]:
            np.testing.assert_allclose(r['price'],np.linalg.norm(np.sum(list(r['blocks'].values()),axis=0))+r['extra'])
            np.testing.assert_allclose(r['extra'],sum(missing(s,h)for h in lag.parts(s)))
        tr=t['data'][s]
        def verify_weight(v,k):
            q0=np.array(v['W'])
            a=retest(q0,s,k)
            for j in a:np.testing.assert_allclose(a[j],v['test'][j],rtol=1.e-7,atol=5.e-12)
            return q0,a
        verify_weight(b['data'][s],0)
        bank={int(k):diss(s,int(k),verify_weight(v,int(k)))for k,v in tr['candidates'].items()}
        bank[30]=diss(s,30,None)
        cut,t0=tr['best']
        assert 0<=t0<=1
        np.testing.assert_allclose(min(tr['trials'].values()),tr['price'])
        if ang is not None:
            by,op=main_terms(ang,s)
            data={tag:pieces(ang,rh,s,tag)[0]for tag in by}
            p=(1-t0)*bank[0][0]+t0*bank[cut][0];z=t0*bank[cut][1]
            r=dynamic_rows(s,data,op,(p,z))
            for tag,v in r.items():np.testing.assert_allclose(v,tr['blocks'][tag],rtol=1.e-6,atol=1.e-10)
            val=sum(nodes.add(s,tag,L,op)for tag,L in data.items())
            np.testing.assert_allclose(val,n['caps'][s],rtol=1.e-6,atol=1.e-10)
        assert np.max(np.array(n['caps'][s])-lag.remainder(s)[:,1:])<1.e-10
    for d in (b,t,raw):
        for k,v in rebill(d['data']).items():
            np.testing.assert_allclose(v['matrix'],d['budgets'][k]['matrix'],rtol=1.e-8)
    for k,r in nodes.recost(n['caps']).items():
        for z in ('fees','matrix','total'):np.testing.assert_allclose(r[z],n['budgets'][k][z],rtol=1.e-7)
        print(k,r['total'])
if __name__=='__main__':
    if len(sys.argv)>1:checks(Path(sys.argv[1]),Path(sys.argv[2]))
    else:checks()
