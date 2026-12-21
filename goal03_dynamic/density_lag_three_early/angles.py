"""Readout of constructive/destructive feedback into ranks 1..5."""
from budget import *
def weighted(E,H,W,X,shape):
    # Chart of creation-removal weight moments. Includes rank support.
    y=defaultdict(list)
    for tag in sorted(set(shape)):
        a=[i for i,b in enumerate(shape)if b==tag]
        h=(H==tag).sum(axis=1);k=(H==122-tag).sum(axis=1)
        y[tag]=h+k+1
    return y
def cross(api,E,ops,d=18):
    t=Time(d);W=t.assignment(E)
    k=z0(E)
    src=np.load(tmp/(code(E)+str(d)+'.npz'))
    mask=src['h3']<128**4
    ids,L=shift5(api,ops,(k,),decode(src['h3'][mask]),src['v3'][mask])
    H,n,w,X=applied(E,d,api,ops)
    assert len(ids)==len(n)
    assert np.array_equal(digest(ids,5),H)
    R=X-L
    old=json.loads((top/'dynamic.json').read_bytes())['rows']
    part=np.stack([lowergrams(E,H,n,w,L),lowergrams(E,H,n,w,R),lowergrams(E,H,n,w,X)])
    out={};dev=0.;N=f.Nodes(10)
    for name,M in W.items():
        values=np.einsum('ti,qnij,tj->qnt',M,part,M)
        val=np.array(old[name]['kernel'])
        dev=max(dev,float(np.max(abs(values[0]-val[:6]))))
        axes=values[:,1:]@N.w
        corr=(axes[2]-axes[0]-axes[1])/(2*np.sqrt(axes[0]*axes[1]))
        out[name]=dict(norm2=axes.tolist(),correlation=corr.tolist())
    assert dev<1e-9,dev
    print(code(E),dev,flush=True)
    return dict(rows=out,max_old_difference=dev)
if __name__=='__main__':
    ops=spans_array((),raw())
    with native()as api:data={code(E):cross(api,E,ops)for E in selected()}
    p=local/'correlations.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for h,v in data.items():
            for k,x in v['rows'].items():
                for j,y in x.items():np.testing.assert_allclose(y,old[h]['rows'][k][j],rtol=1e-7,atol=1e-9)
