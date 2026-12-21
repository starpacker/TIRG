"""Center moments, momentum-sensitive fourth powers and a compatible L2 dilation bound."""
from freq import *
from axis import axis_bound
def priced(X,i,t,w,S):
    l=9*sum(abs(x)for x in i)+lag.f.m*max(map(abs,i))
    E=X.reshape(12,-1)**2
    def at(p):
        r=min((2*b-(4*(1-1/p)-2*e)*l)/p for b,e in [(40.497,.68261479),(43.27802432937124,.632310375)])
        return np.exp(.004*max(r,0.)*t)*axis_bound(E,p,i,lag.circular)
    vals={k:at(2*k/(k-2))for k in range(4,25,2)}
    c=np.min([v*float(S[str(k)])for k,v in vals.items()],axis=0)
    return np.array([at(2.)@w,vals[4]@w,c@w,float(S['2'])])
def price_axis(c,sub):
    rows=[]
    t,w=weight(sub)
    fields=lag.f.read('density_force_p/center.json')
    for s,i in zip('acd',lag.f.root):
        S=fields[str(tuple(sorted(map(abs,i))))]['moments']
        x=c.get(s,np.zeros((12,len(w))))
        rows.append(priced(x,i,t,w,S))
    return fees(np.asarray(rows))
def compatible(G,s,trial,P,Z):
    ans=np.zeros(12)
    for n in range(1,9):
        W=np.linalg.inv(P+.008*(1-.68261479)*2.974*(n-1)*Z)
        U=[root(x)for x in G[n]]
        q=0.
        for a,X in enumerate(U):
            for b,Y in enumerate(U):
                v=X.T@W[10*a:10*a+10,10*b:10*b+10]@Y
                q+=np.trace(v)if a==b else np.linalg.svd(v,compute_uv=False).sum()
        ans[n]=sqrt(max(0.,q))
    higher=np.sum(list(trial['rows'].values()),axis=0)
    return np.linalg.norm(higher+ans)
def runall(gram,sub=16):
    low={s:np.pad(np.sqrt(grams(z,controls(sub))),((0,3),(0,0),(0,0)))for s,z in gram.items()}
    high=dict(np.load(hereb/('angles'+str(sub)+'.npz')))
    merged={s:low[s]+high[s]for s in 'ad'}
    parts=dict(low=price_axis(low,sub),high=price_axis(high,sub),bern=price_axis(merged,sub))
    more=json.loads((hereb/'dilation.json').read_bytes())
    M=np.array(parts['bern']['matrix'])
    choices={}
    for s,j in [('a',0),('d',2)]:
        d=more[s]
        extra=d['contact']
        options={'bern':M[j,0],'split':parts['low']['matrix'][j][0]+d['best']}
        for t,v in d['trials'].items():
            P,Z=constraint(s,{int(k):u for k,u in d['frequency'].items()},float(t))
            options[t]=compatible(gram[s],s,v,P,Z)+extra
        M[j,0]=min(options.values())
        choices[s]=options
    parts['all']=fees(M)
    return dict(parts=sub,budgets=parts,options=choices)
if __name__=='__main__':
    with np.load(hereb/'mixed_gram.npz')as src:q=runall(dict(src))
    print(q)
    path=hereb/'final.json'
    if '--store'in sys.argv:
        with path.open('x')as g:json.dump(q,g,indent=1);g.write('\n')
    if path.exists():
        old=json.loads(path.read_bytes())
        for name,x in old['budgets'].items():np.testing.assert_allclose(x['matrix'],q['budgets'][name]['matrix'])
