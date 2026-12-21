"""Merge all labelled OU and D4 kernels after the d=4 first-cut projection."""
from flow import *
def files():
    return [filename(E) for E in groups()]
def consume():
    names=set()
    for path in files():
        with np.load(path)as g:
            names.update(k.split('_')[0]for k in g.files)
    d=defaultdict(list)
    for t in sorted(names):
        if len(t)==1:E=(f.root['acd'.index(t)],)
        else:
            i,s,l=key(t.replace('-','/'))
            E=canon((i,)+tuple(b for b,w in s))
        d[E].append(t)
    for E,labels in sorted(d.items(),key=lambda x:len(x[0])):
        yield E,labels
def kernels(E,labels):
    rows=defaultdict(list)
    for path in files():
        with np.load(path)as g:
            for k in labels:
                if k+'_keys'in g:rows[k].append((g[k+'_keys'],g[k+'_values']))
    h=sorted({bytes(x)for vals in rows.values()for H,V in vals for x in H})
    cols={a:j for j,a in enumerate(h)}
    results={}
    for k,vals in rows.items():
        b=np.zeros((len(h),vals[0][1].shape[1]))
        for H,V in vals:
            ids=[cols[bytes(x)]for x in H]
            b[ids]+=V
        results[k]=b
    return [tuple(t)for t in h],results
def scan(E,labels):
    H,tot=kernels(E,labels)
    ids=encode(np.array(H,np.uint64))
    degree,rate,nu=metrics(ids,E[0],E[1:])
    out={}
    for k,V in tot.items():
        s=np.sqrt(nu@(V*V))
        if len(k)==1:
            a=float(s[0]);b=float((s[1:].reshape(4,10)@f.Nodes(10).w).sum())
            out[k]=[a,b]
        else:out[k]=float(s@f.Nodes(10).w)
    return dict(words=len(H),norms=out)
def pilot():
    ans={}
    for E,l in consume():
        d=scan(E,l)
        ans[code(E)]=d
        print(code(E),d['words'],list(d['norms'].items())[:2],flush=True)
    dest=top/'scale.json'
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii')as g:json.dump(ans,g,indent=1);g.write('\n')
    else:
        old=json.loads(dest.read_bytes())
        for k,v in ans.items():
            assert v['words']==old[k]['words']
            for t,x in v['norms'].items():np.testing.assert_allclose(x,old[k]['norms'][t],rtol=1e-8,atol=1e-13)
if __name__=='__main__':pilot()
