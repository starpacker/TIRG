"""Leading conditional current coefficients near the fixed comparison OU generator."""
from pair import *
from transfer import K,diff
O=(0,0,0)
e0=F('.02')*sum(K[k]/q[k]for k in K)-F('.824')*(1+sum(1/q[k]for k in K)/2)-F('.824')**3/6
@lru_cache(None)
def gradient(i):
    W=Counter()
    if i==O:W[()]=e0
    W[(i,)]=F('1.974')-(F('.824')**2+sum(1/x for x in q.values()))/2
    for j in q:
        k=diff(i,j)
        if k in q:
            h=q[i]+q[j]+q[k]
            # weighted symmetrization of the original drift coefficient
            p=sum(q[b]*(F(K[i]+K[j]+K[k]-2*K[b],100)-F('.412'))for b in (i,j,k))
            W[tuple(sorted((j,k)))]+=p/h
    return W
def components(c,k,split):
    obs=camera(c)
    J=Counter();R=Counter()
    for i in q:
        j=diff(k,i)
        if j not in q:continue
        u=((K[i]-K[k])*q[i]+(K[j]-K[k])*q[j])/(50*(q[i]+q[j]+q[k]))
        if i in obs:
            if j in obs:J[tuple(sorted((i,j)))]+=u
            continue
        m=2*u/(q[i]+(q[j]if j not in obs else 0)) if split else (1+(j in obs))*u/q[i]
        if j in obs:
            for W,t in gradient(i).items():
                if not set(W)<=set(obs):continue
                for X,a in Wick_product((j,),W):R[X]+=m*t*a
            for a in obs:
                for b in obs:
                    d=diff(diff(i,a),b)
                    if d in obs:
                        for X,h in Wick_product((j,),tuple(sorted((a,b,d)))):R[X]-=m*h/6
        else:
            # Gaussian derivative identity E[Y_j S_i|O]=q_j^-1 E[partial_-j S_i|O].
            for W,t in gradient(i).items():
                if neg(j)not in W:continue
                U=list(W);U.remove(neg(j))
                if not set(U)<=set(obs):continue
                R[tuple(U)]+=m*W.count(neg(j))*t/q[j]
            for a in obs:
                b=diff(k,a)
                if b in obs:R[tuple(sorted((a,b)))]-=m/(2*q[j])
    return J,R
def proj(V):
    G=Counter()
    for k,D in V.items():
        for H,v in D.items():G[tuple(sorted(H+(neg(k),)))]+=q[k]*v
    out={}
    for k,D in V.items():
        R=Counter(D)
        for W,u in G.items():
            if neg(k)not in W:continue
            B=list(W);B.remove(neg(k))
            R[tuple(B)]-=W.count(neg(k))*u/sum(q[j]for j in W)
        out[k]=Counter({H:x for H,x in R.items()if x})
    return out
def calc():
    out={}
    for c in 'AB':
        cols={k:components(c,k,False)for k in camera(c)}
        J={k:V[0]for k,V in cols.items()}
        D={k:V[1]for k,V in cols.items()}
        assert proj(J)==J
        if c=='A':
            assert not any(J.values())
            V=proj(D)
            assert V==proj({k:components(c,k,True)[1]for k in camera(c)})
        else:V=J
        assert V==proj(V)
        weights=Counter();rows=[]
        for k,t in V.items():
            for H,v in t.items():
                assert tuple(sum(i[j]for i in H)for j in range(3))==k
                weights[len(H)]+=mass(H,v)
                rows.append([k,H,str(v)])
        m=sum(weights.values())
        net=load('density_filter_pair/checked.json')[c]['net']['history']
        R=tuple(fmt(m+(F(net[i])if c=='A'else F()),bool(i))for i in (0,1))
        out[c]=dict(order=4 if c=='A'else 2,static=fmt(m),total=R,degree={str(d):fmt(y)for d,y in weights.items()},rows=rows)
        print(c,weights.keys(),len(rows),fmt(m),R)
    return json.loads(json.dumps(out))
if __name__=='__main__':
    data=calc()
    path=here/'current.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(data,f,indent=2);f.write('\n')
    else:assert data==json.loads(path.read_bytes())
