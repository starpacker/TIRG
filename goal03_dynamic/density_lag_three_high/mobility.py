"""Orbit-aware occupancy prices in the real semigroup weighted estimate."""
from ellipse import *
from tighter import cost4
def powers(E,V,S):
    out={}
    for sub in subsets(len(S)):
        read=tuple(S[j][0]for j in sub)
        vals=np.zeros((len(V)+len(read),V.shape[1]))
        for mask in product(range(2),repeat=len(read)):
            for m in range(4,len(V)):
                gain=read_cost(E,read,mask,m)if read else 1.
                vals[m+len(read)-2*sum(mask)]+=V[m]*gain
        out[''.join(str(j)for j in sub)]=np.sqrt((vals*vals).sum(axis=0)).tolist()
    return out
def assess(E,N,G):
    values={};records={}
    for tag,T in N.assignment(E).items():
        bound=np.zeros((10,len(T)))
        for m,p in G.items():
            A=np.einsum('ti,nij,tj->nt',T,p,T,optimize=True)
            bound[int(m)]=np.sqrt(np.maximum(A,0)).sum(axis=0)
        t=tag.replace('-','/')
        i,s,k=key(t)
        val=direct(i,s,k,bound**2)
        dyn=cost4(t,powers(E,bound,s),bound**2)
        records[tag]=[float(val[0]),dyn]
        val[0]=min(val[0],dyn)
        values[tag]=val.tolist()
    return values,records
def screening():
    angular=json.loads((stage/'angular.json').read_bytes())
    out={};allprices={};N=Time(18)
    for E in selected():
        vals,rec=assess(E,N,angular[code(E)]['gram'])
        allprices.update(vals)
        out[code(E)]=rec
    out['joint']=aggregate(allprices,lambda _:True)
    print(out['joint'])
    return out
if __name__=='__main__':
    data=screening()
    p=stage/'mobility.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        np.testing.assert_allclose(data['joint']['matrix'],old['joint']['matrix'],rtol=2e-7,atol=1e-10)
