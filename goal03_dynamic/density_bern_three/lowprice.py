"""Positive lag controls for the two D5 costs of the existing low branch."""
from enclose import *
from tighter import circular
def direct_positive(i,s,k,V,w,improved):
    old=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
    field=scalar(i)if improved else old
    store={}
    def a0(a,l):
        b=a-len(s)/l
        if b<.125:return np.inf
        if b not in store:store[b]=float(circular(V,1/b)@w)
        return f.shift(i,s,k,a,l)*store[b]
    def choose(a):return min(a0(a,t)for t in (range(12,117,4)if s else[12]))
    return np.array([choose(.5),choose(.25),min(choose(.5-1/t)*float(field[str(t)])for t in range(4,25,2)),float(field['2'])])
def latest(E,D,cells,improved):
    N=Time(18)
    if cells:
        P,eps=render(E,cells,N)
        W={t:np.vstack([v.reshape(-1,18),np.eye(18)])for t,v in P.items()}
    else:W=N.assignment(E)
    out={}
    for t,T in W.items():
        w=np.r_[np.full(37*cells,1./(37*cells)),np.full(18,eps.get(t,0.))]if cells else f.Nodes(10).w
        V=np.zeros((8,len(T)))
        for n,table in D.items():V[int(n)]=sum(np.sqrt(evaluate(T,M))for M in table)**2
        out[t]=direct_positive(*key(t.replace('-','/')),V,w,improved).tolist()
    return out
def moving(A,rates,k,cells,M):
    # Integral over the D4 position for b=1,2,3. The ramp L=(b-k-u)_+ is affine on every cell.
    qa=sum(f.q(j)for j in A)*f.h
    qb=rates*f.h
    terms=[np.ones(len(rates))]
    v=np.ones(len(rates))
    for j in range(1,M+1):
        v*=-qb/(j+1)
        terms.append(-qa*terms[-1]/(j+1)+v)
    cap=np.maximum(np.arange(1.,4.)-k,0.)
    rem=cap[None,:]*(np.maximum(qa,qb)[:,None]*cap[None,:])**(M+1)/factorial(M+1)
    vals=[]
    for c in range(cells):
        a=np.maximum(cap-c/cells,0.)[None,:]
        b=np.maximum(cap-(c+1)/cells,0.)[None,:]
        X=np.repeat(terms[-1][:,None,None],3,axis=2)
        for g in terms[-2::-1]:X=linear(X,a,b)+g[:,None,None]
        vals.append(linear(X,a,b))
    return np.concatenate(vals,axis=1),rem
def middle(A,D,op,cells,improved,M=43):
    out={};err=0.;res=0.
    m=(M+2)*cells if cells else 10
    wt=np.full(m,1./m)if cells else f.Nodes(10).w
    if cells:
        u=f.Nodes(10).u*cells;j=u.astype(int);s=u-j
        P=np.stack([comb(M+1,k)*s**k*(1-s)**(M+1-k)for k in range(M+2)],axis=1)
    for k in range(3):
        V=np.zeros((8,m))
        for d,tab in D.items():
            rates=np.asarray(tab['rates'])
            gram=np.asarray(tab['gram'])
            old=lag(A,rates)[:,10*k:10*k+10]
            tail=0.
            if cells:
                X,R=moving(A,rates,k,cells,M)
                tail=np.linalg.norm((R*np.sqrt(np.diagonal(gram,axis1=1,axis2=2))).sum(axis=1))
                res=max(res,tail)
                ref=np.einsum('tv,ntvs->nts',P,X.reshape(-1,cells,M+2,3)[:,j])
                err=max(err,float(np.max(np.abs(ref-old))))
            else:X=old
            V[int(d)]=np.sqrt(np.maximum(0.,np.einsum('nts,nsj,ntj->t',X,gram,X)))+tail
        levels=(op@V)**2
        for u,i in enumerate(A):
            s=tuple((q0,0)for q0 in A[:u]+A[u+1:])
            t=f.shape_name(i,s,k)
            y=direct_positive(i,s,k,levels,wt,improved)
            if t not in out:out[t]=np.zeros(4)
            out[t][:3]+=y[:3];out[t][3]=y[3]
    assert err<1e-11,err
    return {t:v.tolist()for t,v in out.items()},err,res
def table(cells,improved):
    late={};ms={};err={};tail={}
    op=np.asarray(read(local/'middle5.json')['op'])
    ref=read(stage/'response.json')['parts']
    gram=read(root3/'lower.json')
    for E in selected():
        G=gram[code(E)]
        late.update(latest(E,G['latest'],cells,improved))
        for A in intermediate(E):
            t=code(A)
            cost,err[t],tail[t]=middle(A,G['middle'][t],op,cells,improved)
            assert not (set(ms)&set(cost))
            ms.update(cost)
    parts=dict(end=ref['end'],latest=aggregate(late,lambda _:True),middle=aggregate(ms,lambda _:True))
    if not cells and not improved:
        for name,item in parts.items():np.testing.assert_allclose(item['matrix'],ref[name]['matrix'],rtol=3e-8,atol=1e-13)
    V=np.array(parts['end']['matrix'])
    for kind in ('latest','middle'):V[:,:3]+=np.asarray(parts[kind]['matrix'])[:,:3]
    joint=fees(V)
    if cells:
        V[:,:3]+=np.asarray(read(root3/f'beta{cells}.json')['best']['matrix'])[:,:3]
    else:V[:,:3]+=np.asarray(read(herep/'apply.json')['combined']['best']['matrix'])[:,:3]
    result=fees(V)
    print(cells,improved,'parts',[a['total']for a in parts.values()],'low',joint['total'],'joint',result['total'],flush=True)
    return dict(roundtrip=err,tail=tail,parts=parts,low=joint,joint=result)
if __name__=='__main__':
    obj={str(n)+('_g'if flag else ''):table(n,flag)for n in (0,1,4)for flag in (False,True)}
    path=root3/'lowprice.json'
    if '--store'in sys.argv:
        with path.open('x')as fp:json.dump(obj,fp,indent=1);fp.write('\n')
    else:
        old=read(path)
        for k,c in obj.items():np.testing.assert_allclose(c['joint']['matrix'],old[k]['joint']['matrix'],rtol=1.e-7)
