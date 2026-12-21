"""Real-propagation prices with transported occupations instead of universal read powers."""
from counted import *
from ast import literal_eval
from angular import orbit_codes
@cache
def emission(E):
    old=ordered()
    S=needed(E)
    summary={}
    uniq=set(j for h in S for j in h)
    O=orbit(E)
    n0=np.arange(123)[:,None]
    b0,m0=metric_occ(E,n0)
    x,y=np.indices((123,123))
    ip=(rad+mom[x]+mom[y]).ravel()
    nodes=np.column_stack([x.ravel(),y.ravel()])
    b2,m2=metric_occ(E,nodes)
    def power(Q,h):
        if not h:return np.ones(len(Q))
        p=(Q==h[0]).sum(axis=1)
        if len(h)==1:return p
        return p*((Q==h[1]).sum(axis=1)-int(h[0]==h[1]))
    for v,(a,b)in enumerate(channels):
        mix=old[v]
        if b==0:summary[a,b]={h:(0.,0.,0.)for h in S};summary[a,b][()]=(mix.max(),mix.max(),1.);continue
        avg={h:np.zeros_like(mix)for h in S}
        fixed={h:np.zeros_like(mix)for h in S}
        if b==1:
            for h in S:
                avg[h][rad+mom]=mix[rad+mom]*b0[h]
                fixed[h][rad+mom]=mix[rad+mom]*power(n0,h)
        elif a==2 and b==2:
            den=iv[x.ravel()]*iv[y.ravel()]
            Z=np.bincount(ip,weights=den,minlength=2*rad+1)
            C=np.divide(mix,Z,where=(Z>0),out=np.zeros_like(mix))
            for h in S:
                avg[h]=C*np.bincount(ip,weights=den*b2[h],minlength=2*rad+1)
                fixed[h]=C*np.bincount(ip,weights=den*power(nodes,h),minlength=2*rad+1)
        else:
            assert a==1
            for j in range(123):
                Q,l,c=sets_j(j,b)
                w=c*(-1/6 if b==3 else -.412-.18*(f.ix[Q[:,0]]*f.ix[Q[:,1]]).sum(axis=1))/iv[j]
                wt=metric_occ(E,Q)[0]
                for h in S:
                    avg[h][rad+mom[j]]=w@wt[h]
                    fixed[h][rad+mom[j]]=w@power(Q,h)
        np.testing.assert_allclose(avg[()],mix,rtol=4e-11)
        summary[a,b]={h:(fixed[h].max(),avg[h].max(),(avg[h][mix>0]/mix[mix>0]).max())for h in S}
    return summary
def classes(E):
    c=code(E)
    vals=read(stage/'angular.json')[c]['gram']
    offsets=Counter()
    out={}
    for n,r in ((4,3),(5,2),(5,3)):
        L=n+r-1
        for a,b in channels:
            m=L-a+b
            if m<4:continue
            if L==7 and c!='ddc':out[L,a,b]=np.array(vals[str(m)][offsets[m]])
            offsets[m]+=1
    for n in (6,7):
        if n==7 and c!='ddc':continue
        src=read(site0/(c+str(n)+'.json'))
        for ab,M in src['matrices'].items():
            a,b=map(int,ab)
            out[n,a,b]=np.asarray(M)
    for n,r in ((4,3),(5,2),(5,3)):
        m=n+r-1
        out[n,1,r]=np.asarray(vals[str(m)][offsets[m]])
        offsets[m]+=1
    return out
def evaluate(T,M):return np.maximum(0.,np.einsum('ti,ij,tj->t',T,M,T))
def combine(E):
    raw=read(site/'counted.json')[code(E)]
    N=Time(18);W=N.assignment(E)
    T=np.vstack(list(W.values()))
    cov={int(n):{literal_eval(h):sum(np.sqrt(evaluate(T,v[h]))for v in series)**2 for h in series[0]}for n,series in raw.items()}
    for n in (6,7):
        if n==7 and code(E)=='dac':continue
        test=evaluate(T,read(site0/(code(E)+str(n)+'.json'))['input'])
        assert (cov[n][()]-test).min()>-3e-10
        cov[n][()]=test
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
            # First take all tested occurrences from the new block.
            bound=np.minimum(pref*comb(n,a)*cov[n][()]*C[h][1],v*C[h][2])
            for js in subsets(len(h))[1:]:
                rest=tuple(h[j]for j in range(len(h))if j not in js)
                prior=tuple(h[j]for j in js)
                bound+=pref*comb(n-len(prior),a)*cov[n][prior]*C[rest][0]
            Z[h][m]+=np.sqrt(bound)
    return Z,W
def adjusted(E,V,s):
    out={}
    for js in subsets(len(s)):
        read=tuple(s[j][0]for j in js)
        vals=np.zeros((len(V[()])+len(read),V[()].shape[1]))
        den=prod(iv[idx[g]]for g in read)
        for mask in product(range(2),repeat=len(read)):
            labels=tuple((122-idx[g]if r else idx[g])for g,r in zip(read,mask))
            shifts=tuple(1-r+(1-2*r)*labels[:j].count(labels[j])for j,r in enumerate(mask))
            for m in range(4,len(V[()])):
                if not read:price=V[()][m]
                else:
                    cost=V[tuple(sorted(labels))][m]**2
                    if len(labels)==2:
                        x,y=labels
                        if x==y:
                            if not mask[0]:cost+=4*V[(x,)][m]**2+2*V[()][m]**2
                        else:cost+=shifts[0]*V[(y,)][m]**2+shifts[1]*V[(x,)][m]**2+shifts[0]*shifts[1]*V[()][m]**2
                    elif not mask[0]:cost+=V[()][m]**2
                    price=np.minimum(np.sqrt(cost*den),read_cost(E,read,mask,m)*V[()][m])
                vals[m+len(read)-2*sum(mask)]+=price
        out[''.join(map(str,js))]=np.sqrt((vals*vals).sum(axis=0)).tolist()
    return out
def scope():
    rows={};compare={}
    for E in selected():
        Z,W=combine(E)
        for j,t in enumerate(W):
            A={h:v[:,10*j:10*j+10]for h,v in Z.items()}
            label=t.replace('-','/')
            i,s,k=key(label)
            V=A[()]
            orig=weighted(E,V,s)
            now=adjusted(E,A,s)
            assert max(np.max(np.array(now[slot])-orig[slot])for slot in now)<1.e-10
            v=direct(i,s,k,V**2)
            a=cost4(label,orig,V**2)
            b=cost4(label,now,V**2)
            compare[t]=[a,b]
            v[0]=min(v[0],b)
            rows[t]=v.tolist()
        print(code(E),aggregate(rows,lambda _:True),flush=True)
    return dict(shape=compare,detailed=rows,all=aggregate(rows,lambda _:True))
if __name__=='__main__':
    y=scope()
    p=site/'occ.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(y,g,indent=1);g.write('\n')
    else:
        old=read(p)
        np.testing.assert_allclose(y['all']['matrix'],old['all']['matrix'],rtol=2.e-7)
