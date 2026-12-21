"""Necessary prices within the direct gamma / moving-weight formulas."""
from dual import *
from tighter import cost4
def price0(data,Q):
    N=Time(18)
    rows={};moved={};paid={}
    for E in selected():
        c=code(E)
        U=data['prices'][c]['gram']
        for tag,T in N.assignment(E).items():
            t=tag.replace('-','/')
            i,s,k=key(t)
            H=np.zeros((10,len(T)))
            for h,G in U.items():H[int(h)]=np.maximum(0,np.einsum('ti,ij,tj->t',T,G,T))
            values=direct(i,s,k,H)
            rows[tag]=values.tolist()
            mult={}
            for group in subsets(len(s)):
                read=tuple(s[x][0]for x in group)
                floor=Q(E,read)
                mult[''.join(map(str,group))]=np.sqrt(floor@H).tolist()
            dyn=cost4(t,mult,H)
            paid[tag]=dict(direct=values[0],movement=dyn)
            moved[tag]=[min(values[0],dyn),*values[1:]]
    return dict(direct=aggregate(rows,lambda _:True),movement=aggregate(moved,lambda _:True),shape=paid)
def top(E,read):
    if not read:return np.ones(10)
    t=np.zeros(10)
    t[8:]=prod(iv[idx[k]]for k in read)
    return t
if __name__=='__main__':
    data=json.loads((site0/'dual.json').read_bytes())
    r=price0(data,top)
    print(r['direct'],r['movement'])
    p=site0/'floor.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(r,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for n in ['direct','movement']:np.testing.assert_allclose(r[n]['matrix'],old[n]['matrix'],rtol=1.e-8)
