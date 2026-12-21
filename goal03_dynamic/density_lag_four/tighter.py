"""Reprice the same projected energies via complex circular fourth moments."""
from charge4 import *
from math import comb
@cache
def gram4(d):
    w=np.zeros((d,d,2*d-1))
    for i in range(1,d):
        for j in range(1,d):
            for r in range(min(i,j)+1):
                n=i+j-2*r
                w[i,j,n]+=comb(i,r)*comb(j,r)*factorial(r)*sqrt(factorial(n)/factorial(i)/factorial(j))/2
    return w
def circular(E,p):
    assert p>=2 and not E[0].any()
    if p==2:return np.sqrt(E.sum(axis=0))
    n=np.arange(len(E))
    naive=np.sqrt(((p-1)**n)@E)
    a=min(1.,2-4/p)
    power=(p-1)/3 if p>=4 else 3**(a-1)
    U=np.sqrt(E*(power**n)[:,None])
    q=np.einsum('ijt,in,jn->tn',gram4(len(E)),U,U,optimize=False)
    c4=(8/3*(q*q).sum(axis=0))**.25
    if p<4:c4=c4**a*np.sqrt((3**(n*a))@E)**(1-a)
    return np.minimum(c4,naive)

def direct(i,s,k,E):
    field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
    N=f.Nodes(10)
    def a0(a,l):
        b=a-len(s)/l
        if b<.125:return np.inf
        return float(f.shift(i,s,k,a,l)*(circular(E,1/b)@N.w))
    def choose(a):return min(a0(a,t)for t in (range(12,117,4) if s else [12]))
    return np.array([choose(.5),choose(.25),min(choose(.5-1/t)*float(field[str(t)]) for t in range(4,25,2)),float(field['2'])])
@cache
def drift(k,p):
    return float(circular(upperD(k)[:,None],p)[0])
def cost4(t,raw,B):
    i,s,k=key(t)
    N=f.Nodes(10)
    V={tuple(map(int,b)):np.asarray(x)for b,x in raw.items()}
    left=tuple(range(len(s)));past=()
    T=(k+N.u)*f.h
    x0=T
    for step in sorted({b for a,b in s}|{0},reverse=True):
        dt=x0-step*f.h
        q=speed(z.total((i,)+tuple(s[j][0]for j in left)))
        def product(j,other):
            allslots=other+past
            b=s[j][0]
            cand=[]
            for r in (6,8,10,12,16):
                for l in ((16,24,40,64) if allslots else (32,)):
                    p=1/(.5-1/r-len(allslots)/l)
                    pre=drift(b,r)
                    pre*=prod(gamma(1+l*.5)**(1/l)/sqrt(f.q(s[a][0]))for a in allslots)
                    cand.append(pre*circular(B,p))
            return np.exp(40.497*T)*np.min(cand,axis=0)
        R={():V[()]}
        for b in sorted((b for b in V if b),key=len):
            counts=Counter(s[u][0]for u in b)
            noise=0.;force=0.
            for tag,n in counts.items():
                j=next(x for x in b if s[x][0]==tag)
                rem=tuple(x for x in b if x!=j)
                noise+=n*n*R[rem]**2
                force+=n*product(j,rem)
            R[b]=np.sqrt(V[b]**2+dt*noise)+dt*force
        arrived=tuple(u for u in left if s[u][1]==step)
        past+=arrived
        left=tuple(u for u in left if s[u][1]<step)
        V={a:np.exp(q*dt)*R[tuple(sorted(a+arrived))]for a in (tuple(left[j]for j in pos)for pos in subsets(len(left)))}
        x0=step*f.h
    assert not left
    return float(N.w@V[()])
def reprice(data):
    rows={}
    for t,d in data['rows'].items():
        E=np.array(d['kernel'])
        parts=np.array(d['parts'])
        np.testing.assert_allclose(parts.sum(axis=0),E[6],rtol=2e-9,atol=2e-15)
        if len(t)==1:
            i=f.root['acd'.index(t)]
            G=sum(direct(i,(),k,E[:,10*k:10*k+10])for k in range(4))
            G[-1]/=4
        else:
            a=t.replace('-','/')
            G=direct(*key(a),E)
            G[0]=min(G[0],cost4(a,d['raw'],E))
        rows[t]=np.minimum(G,d['charge']).tolist()
    exact=aggregate(rows,lambda _:True)
    each={str(n):aggregate(rows,lambda t:len(t.split('-')[0])==2*n+1)for n in [0,1,2]}
    print(exact,{k:t['total']for k,t in each.items()})
    return dict(total=exact,unread=each,rows=rows)
if __name__=='__main__':
    dest=top/'dynamic.json'
    if '--store'in sys.argv:
        d=digest4()
        assert len(d['rows'])==80
        with dest.open('x',encoding='ascii')as g:json.dump(d,g,separators=(',',':'));g.write('\n')
    d=json.loads(dest.read_bytes())
    report=reprice(d)
    receipt=top/'price.json'
    if '--store'in sys.argv:
        with receipt.open('x',encoding='ascii')as g:json.dump(report,g,indent=1);g.write('\n')
    else:
        old=json.loads(receipt.read_bytes())
        for k,v in report['rows'].items():np.testing.assert_allclose(v,old['rows'][k],rtol=3e-8,atol=2e-12)
