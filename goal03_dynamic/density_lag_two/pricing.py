"""Disjoint D4 blocks. Original real energy and circular price, no physical sign claim."""
from pair import *
def read2(name):return json.loads((pairhome/(name+'.json')).read_bytes())
def proposal():
    six=read2('six')
    high=read2('angular2')['parts']
    low=read2('through')['blocks']
    k1=1.974-.824*.824/2-iv.sum()/2
    sources={}
    for s,b in low.items():
        a=six['norm6_'+s]
        d=six['merged6_'+s]
        c=six['x6_'+s]
        h=high[s]
        assert a['labels']==h['labels']==[t.replace('-','/')for t in b['labels']]
        assert c['out']==a['info']['union']
        np.testing.assert_allclose(d['earlier'],b['post'],rtol=1e-7,atol=1e-16)
        def mag(x):return np.sqrt(np.maximum(0.,x))
        old=np.zeros((11,len(a['time'])))
        old[:6]=mag(b['post'])
        old[6:8]=mag(b['up'])
        signed=old.copy()
        signed[:6]=mag(d['combined'])
        sixth=np.zeros_like(signed)
        sixth[6]=mag(c['energy'])+6*abs(k1)*np.array(a['time'])
        sixth[7:9]=mag(d['upper7_8'])
        last=np.array(h['orders'])
        for j,key0 in enumerate(a['labels']):
            assert key0 not in sources
            part=slice(j*10,j*10+10)
            sources[key0]=dict(low=old[:,part],with_returns=signed[:,part],up6=sixth[:,part],
               six_by_itself=np.vstack((mag(d['new']),sixth[6:]))[:,part],high=last[:,part])
    assert len(sources)==33
    return sources
def assess(data):
    streams={}
    for name,items in [('low',['low']),('added',['six_by_itself']),('through6',['with_returns','up6']),
                       ('high',['high']),('all',['with_returns','up6','high'])]:
        rows={}
        for tag,groups0 in data.items():
            V=sum(groups0[k]for k in items)
            E=V**2
            g=direct(*key(tag),E)
            rows[tag]=g.tolist()
        streams[name]=dict(total=aggregate(rows,lambda _:True),coincident=aggregate(rows,lambda t:t[2]=='0'),
                       interior=aggregate(rows,lambda t:t[2]!='0'),rows=rows)
    return streams
if __name__=='__main__':print(json.dumps(assess(proposal()),indent=1))
