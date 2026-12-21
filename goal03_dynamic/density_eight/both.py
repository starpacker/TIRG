"""Combine the genuine contact before the cut with the one produced by transport."""
from eight import *
import filter as vec
import collapse as old
sys.path.insert(0,str(location.parent/'density_five'))
import price as pr
assert pr.basepath==location.parent/'density_five'
import combine
from copy import deepcopy
from math import ceil
assert old.here==location.parent/'density_five'
def static():
    data=json.loads((location/'channels.json').read_bytes())
    term=old.base()
    new=defaultdict(lambda:[(F(),F()),(F(),F()),defaultdict(lambda:(F(),F()))])
    z=F(),F()
    v={q(k):k for k in legs}
    for index,y in data['endpoint'].items():
        k,b=old.indices(index)
        remaining=list(legs)
        remaining.remove(v[k]);remaining.remove(v[b])
        d=det(v[k],v[b])
        for j,wt in coeff.items():
            I=old.c.enc(remaining+[plus(v[k],v[b])]+[(0,0,0)]*j)
            C=old.mul(old.bounds(y),wt)
            mark={}
            for a in set(remaining):
                key=','.join(map(str,(k,q(a),d,j,b)))
                f=old.mul(old.bounds(data['static'][key]),wt)
                C=old.add(C,old.mul(f,F(q(a),500)))
                mark[old.c.id0[a]]=f
            for out in [term,new]:
                p,u,m=out[I]
                for a,w in mark.items():m[a]=old.add(m.get(a,z),w)
                out[I]=[old.add(p,C),u,m]
    result={}
    for name,T in [('eight',new),('both',term)]:
        n,x=old.measure(old.expand(T))
        result[name]=dict(orbits=n,prices={'inside':x['inside']})
    return result
def tables():
    _,_,_,hist,_=full()
    oldp=pr.read('density_five/packet')
    before=deepcopy(oldp['pieces'])
    net=defaultdict(dict)
    for (kind,l,label),rows in hist.items():
        i,s=vec.shape(label)
        for key,row in rows.items():
            assert key not in net[i,s,l]
            net[i,s,l][key]=vec.approx(row)
    seen=0
    for (i,s,l),group in before:
        t=(i,tuple(map(tuple,s)),l)
        for row in group:
            k,x,e=row
            if not k[-1]:continue
            # The fifth-sector consumer multiplies every short coefficient
            # by 1/q_b. For a true contact the covariance is already taken.
            y,err=net[t][tuple(k)]
            w=F(k[-1],1000)
            row[1]=[a+(w*b)//1 for a,b in zip(x,y)]
            row[2]=e+ceil(err*w)+1
            seen+=1
    assert seen==sum(map(len,net.values()))==243
    return before
def use(packet):
    # Same rational terminal Gram applies to the combined packet.
    raw=pr.read
    def read(name):
        if name=='density_five/packet':return dict(pieces=packet,degree=32,grid=vec.S)
        return raw(name)
    pr.read=read
    try:return pr.run()
    finally:pr.read=raw
def main():
    prices=json.loads((location/'static.json').read_bytes())
    dyn=use(tables())
    f=combine.solve(dyn,prices['both'],144)
    return dict(price=f,units=dyn['units'],choices=dyn['pieces'])
if __name__=='__main__':
    out=static() if '--static' in sys.argv else main()
    print(json.dumps(out,indent=1))
