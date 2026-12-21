"""Apply the true-semigroup price to positive lag controls, with Taylor defect."""
from grid3 import *
from types import SimpleNamespace
from ast import literal_eval
def fields(E,T):
    raw=read(site/'counted.json')[code(E)]
    cov={int(n):{literal_eval(h):sum(np.sqrt(evaluate(T,v[h]))for v in series)**2 for h in series[0]}for n,series in raw.items()}
    for n in (6,7):
        if n==7 and code(E)=='dac':continue
        cov[n][()]=evaluate(T,read(site0/(code(E)+str(n)+'.json'))['input'])
    S=needed(E)
    M=emission(E)
    Z={h:np.zeros((10,len(T)))for h in S}
    for (n,a,b),block in classes(E).items():
        m=n-a+b
        C=M[a,b]
        v=evaluate(T,block)
        Z[()][m]+=np.sqrt(v)
        pref=factorial(a)*factorial(m)/factorial(n-a)
        for h in S:
            if not h:continue
            bound=np.minimum(pref*comb(n,a)*cov[n][()]*C[h][1],v*C[h][2])
            for js in subsets(len(h))[1:]:
                rest=tuple(h[j]for j in range(len(h))if j not in js)
                prior=tuple(h[j]for j in js)
                bound+=pref*comb(n-len(prior),a)*cov[n][prior]*C[rest][0]
            Z[h][m]+=np.sqrt(bound)
    return Z
@cache
def scalar(i):
    return read(herep/'center.json')[str(tuple(sorted(map(abs,i))))]['moments']
def step(E,label,A,w,time):
    i,s,k=key(label.replace('-','/'))
    raw=raw_rows(E,A,s)
    target=Weighted(i,s,k,A[()]**2,raw)
    target.N=SimpleNamespace(w=w)
    target.t=f.h*(k+time)
    return reprice_shift(target,scalar(i))
def run(cells):
    rows={}
    extra={}
    defect={}
    for E in selected():
        U,tails,err=nodes(E,cells)
        defect[code(E)]=max(err.values())
        W=np.vstack([v.reshape(-1,18)for v in U.values()]+[np.eye(18)])
        X=fields(E,W)
        time=np.repeat(np.arange(1,cells+1)/cells,37)
        mass=np.ones_like(time)/len(time)
        for j,t in enumerate(U):
            a=slice(j*len(time),(j+1)*len(time))
            Z={h:v[:,a]for h,v in X.items()}
            result=step(E,t,Z,mass,time)
            tail=tails.get(t,0.)
            eps=np.zeros(4)
            if tail:
                R={h:v[:,-18:]for h,v in X.items()}
                eps=step(E,t,R,np.full(18,tail),np.ones(18));eps[3]=0.
            extra[t]=eps.tolist()
            rows[t]=(result+eps).tolist()
        print(code(E),aggregate(rows,lambda _:True),flush=True)
    best=aggregate(rows,lambda _:True)
    V=np.array(best['matrix'])
    V[:,:3]+=np.asarray(read(stage/'response.json')['all']['matrix'])[:,:3]
    print('all',fees(V),flush=True)
    return dict(cells=cells,roundtrip=defect,defect=extra,rows=rows,best=best,added_low=fees(V))
if __name__=='__main__':
    for n in ([int(j)for j in sys.argv[1:]if j.isdigit()]or[1,4]):
        q=run(n)
        p=root3/f'cells{n}.json'
        if '--store'in sys.argv:
            with p.open('x')as g:json.dump(q,g,separators=(',',':'));g.write('\n')
        else:
            old=read(p)
            np.testing.assert_allclose(q['best']['matrix'],old['best']['matrix'],rtol=2e-7)
