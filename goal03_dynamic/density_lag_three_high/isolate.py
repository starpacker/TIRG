"""Diagnostics per terminal degree and input block. These are not independent addends."""
from mobility import *
def run():
    data=json.loads((stage/'angular.json').read_bytes())
    N=Time(18)
    results={}
    for E in selected():
        older={}
        cmp=data[code(E)]
        old=json.loads((stage/'mobility.json').read_bytes())[code(E)]
        for tag,T in N.assignment(E).items():
            pre=np.zeros((10,len(T)))
            allrows={}
            for m,G in cmp['gram'].items():
                q0=np.einsum('ti,nij,tj->nt',T,G,T,optimize=True)
                u=np.sqrt(np.maximum(q0,0))
                allrows[int(m)]=u.sum(axis=0)
                if int(m)==6:pre[6]=u[-2:].sum(axis=0)
                elif int(m)==7:pre[7]=u[-1]
            bound=np.zeros_like(pre)
            for r,v in allrows.items():bound[r]=v
            np.testing.assert_allclose(bound@f.Nodes(10).w,cmp['shapes'][tag],rtol=1.e-7)
            t=tag.replace('-','/')
            i,s,k=key(t)
            def fees0(x):return direct(i,s,k,x**2).tolist()
            for group,part in [('oldhigh',pre),('newhigh',bound-pre),*[(str(m),np.identity(10)[m,:,None]*bound)for m in range(4,10)]]:
                results.setdefault(group,{})[tag]=fees0(part)
            np.testing.assert_allclose(fees0(bound)[0],old[tag][0],rtol=1.e-7)
    vals={k:aggregate(s,lambda _:True)for k,s in results.items()}
    print({k:v['total']for k,v in vals.items()})
    return vals
if __name__=='__main__':
    data=run()
    p=stage/'isolate.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for k,v in data.items():np.testing.assert_allclose(v['matrix'],old[k]['matrix'],rtol=2e-7)
