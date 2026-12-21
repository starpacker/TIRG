"""Shift the |X_b| factors with the true semigroup on the remaining first-three-chaos histories."""
from rest import *
from math import gamma
def regenerate():
    packed=build()
    return {f.shape_name(*k):{bytes(h).hex():v.tolist()for h,v in r.items()}for k,r in packed.items()}
def key(s):
    r={b:k for k,b in f.abc.items()}
    t,n=s.split('/')
    return r[t[0]],tuple((r[t[j]],int(t[j+1]))for j in range(1,len(t),2)),int(n)
def subsets(n):
    return [x for b in range(n+1)for x in combinations(range(n),b)]
def rawweights(data):
    groups=defaultdict(list)
    for k in data:
        i,s,l=key(k);groups[canon((i,)+tuple(b for b,t in s))].append(k)
    ops=raw();d4=spans_array((),ops)
    old=json.loads((here/'partial.json').read_bytes())
    out={}
    with native()as api:
        for E,items in groups.items():
            H=sorted(set(h for t in items for h in data[t]))
            i=E[0]
            fo=[tuple(bytes.fromhex(h))for h in H]
            ids,M=prop(api,d4,fo,i,False,E[1:])
            n,lam,w=metrics(ids,i,E[1:])
            R=digest(ids,6)
            for t in items:
                b0,s,l=key(t)
                tags=tuple(idx[b]for b,q in s)
                v=np.array([data[t].get(h,[0.]*10)for h in H])
                y=(M@v)**2*w[:,None]
                dim=6
                est={}
                meter={}
                for take in subsets(len(tags)):
                    den=prod(f.q(s[k][0])for k in take)
                    by=defaultdict(list)
                    for remove in subsets(len(take)):
                        beta=np.ones(len(R));d=defaultdict(int)
                        for pos,x in enumerate(take):
                            b=tags[x];kill=pos in remove
                            h=122-b if kill else b
                            fac=np.maximum(0,(R==h).sum(axis=1)+d[h]+(0 if kill else 1))
                            d[h]+=-1 if kill else 1
                            beta*=fac
                        for a in range(1,dim):
                            total=(beta*(n==a))@y
                            by[a+len(take)-2*len(remove)].append(np.sqrt(total))
                            if not take:meter[a]=total
                    est[take]=np.sqrt(sum(sum(z)**2 for z in by.values())/den)
                B=np.asarray(old['kernel'][t])
                for a,z in meter.items():np.testing.assert_allclose(z,B[a],rtol=1e-7,atol=2e-13)
                out[t]={''.join(map(str,k)):v.tolist()for k,v in est.items()}
            del M,ids
            print(code(E),len(H),len(items),flush=True)
    return out
@cache
def upperD(b):
    q0=f.q(b)
    vals=np.zeros(4);vals[1]=f.lin**2/q0
    for i in f.ms:
        u=tuple(y-x for x,y in zip(i,b))
        if u in idx:vals[2]+=2*(-.412-.18*z.dot(i,u))**2/(f.q(i)*f.q(u))
        for j in f.ms:
            v=tuple(x-y for x,y in zip(u,j))
            if v in idx:vals[3]+=1/(6*f.q(i)*f.q(j)*f.q(v))
    return vals
def speed(i):
    q0=9*sum(map(abs,i))+f.m*max(map(abs,i))
    return max(0,min(a-(1-b)*q0 for a,b in [(40.497,.68261479),(43.27802432937124,.632310375)]))
def cost(t,raw,B):
    i,s,k=key(t)
    N=f.Nodes(10)
    # Entries of V indexed by positions of labels not yet consumed.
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
                    pre=sqrt(((r-1.)**np.arange(4))@upperD(b))
                    pre*=prod(gamma(1+l*.5)**(1/l)/sqrt(f.q(s[a][0]))for a in allslots)
                    raw=pre*np.sqrt(((p-1.)**np.arange(len(B)))@B)
                    cand.append(raw)
            # The Lp propagation growth is bounded by 40.497 for all p>=2.
            return np.exp(40.497*T)*np.min(cand,axis=0)
        R={():V[()]}
        for b in sorted((b for b in V if b),key=len):
            counts=Counter(s[u][0]for u in b)
            noise=0.;drift=0.
            for tag,n in counts.items():
                j=next(x for x in b if s[x][0]==tag)
                rem=tuple(x for x in b if x!=j)
                noise+=n*n*R[rem]**2
                drift+=n*product(j,rem)
            R[b]=np.sqrt(V[b]**2+dt*noise)+dt*drift
        arrived=tuple(u for u in left if s[u][1]==step)
        past+=arrived
        left=tuple(u for u in left if s[u][1]<step)
        V={a:np.exp(q*dt)*R[tuple(sorted(a+arrived))]for a in (tuple(left[j]for j in pos)for pos in subsets(len(left)))}
        x0=step*f.h
    assert not left
    return float(N.w@V[()])
def run_move():
    old=json.loads((here/'partial.json').read_bytes())
    dest=here/'discount.json'
    if '--fast'in sys.argv:raw=json.loads(dest.read_bytes())['raw']
    else:
        cache0=base/'rem3.json'
        d=json.loads(cache0.read_bytes()) if cache0.exists()else regenerate()
        raw=rawweights(d)
    rows={}
    for t,v in raw.items():
        a=old['rows'][t]
        val=min(cost(t,v,np.array(old['kernel'][t])),a[0])
        rows[t]=[val,*a[1:]]
    priced=aggregate(rows,lambda _:True)
    prev=np.array(json.loads((here/'fees.json').read_bytes())['residual_no_unread']['matrix'])
    agg=np.asarray(priced['matrix']).copy()
    agg[:,:3]+=prev[:,:3]
    answer=fees(agg)
    print(answer)
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii')as g:json.dump(dict(raw=raw,rows=rows,all=answer),g,indent=1);g.write('\n')
    else:
        ref=json.loads(dest.read_bytes())
        for k,v in answer.items():np.testing.assert_allclose(v,ref['all'][k],rtol=1e-7,atol=1e-10)
if __name__=='__main__':run_move()
