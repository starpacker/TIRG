"""Audits: fixed total rank counts, labelled hidden shifts and signed Wick products."""
from price import *
sys.path.insert(0,str(here_l.parent/'density_hodge_review'))
import inspect_rows as ir
from itertools import combinations_with_replacement as cw

def count():
    t={0:1}
    groups=[t]
    for d in range(1,7):
        a=Counter()
        for n in range(1,d+1):
            for k in K:
                j=n*co.encode(k)
                for r,c in groups[d-n].items():a[j+r]+=c
        assert all(not x%d for x in a.values())
        groups.append({r:x//d for r,x in a.items()})
    for cam in 'AB':
        for k in view(cam):
            with gzip.open(here_l/(cam+str(K[k])+'.json.gz'),'rt',encoding='ascii')as f:
                head,data=json.load(f)
            assert [v[0]for v in data]==[a[co.encode(k)]for a in groups[1:]]

def checker(cam,k):
    vis=set(view(cam))|set(map(neg,view(cam)))
    def M(i):
        j=diff(k,i)
        if i in vis or i not in q or j not in q:return F()
        d=(q[i]*(q[i]-q[k])+q[j]*(q[j]-q[k]))/(25*(q[i]+q[j]+q[k]))
        return d/q[i] if j in vis else (q[i]-q[k])/(25*(q[i]+q[j]+q[k]))
    assert all(q[i]*M(i)+q[j]*M(j)==(0 if i in vis and j in vis else q[i]*H.h(i,k)+q[j]*H.h(j,k))for i,j in H.pairs(k))
    trace=sum(M(i)/q[j]for i,j in H.pairs(k))
    @cache
    def E(T):
        n=len(T)
        # Rank n from C_{n-1} raised and C_{n+1} contracted with the single matrix leg.
        val=F()
        for j,y in enumerate(T):
            i=diff(k,y)
            if M(i):val+=M(i)*ir.C(i,T[:j]+T[j+1:])/n
        if n==2:val-=trace/2
        if n==1:val+=2*sum(M(i)*ir.C(i,(k,neg(j)))/q[j]for i,j in H.pairs(k))
        return val-fh.P(k,T)
    @cache
    def B(i,R):
        # Test the adjoint in each full word, independent weighted solution.
        if i in vis:return -fh.K(i,k,R)/2
        T=tuple(sorted(R+(i,)))
        d=F();s=F()
        for m,j in enumerate(T):
            if j in vis:continue
            s+=q[j]
            d+=q[j]*fh.K(j,k,T[:m]+T[m+1:])
        return (len(T)*E(T)-d/2)/s
    def exact(T):
        V=F()
        for L,R in ir.multisets(T):
            c,d=len(L),len(R)
            for a in range(2):
                for J in cw(K,a):
                    i=ir.total(L+J)
                    if i not in K:continue
                    U=tuple(sorted(R+tuple(map(neg,J))))
                    term=F()
                    if c+a<=3 and d+a<=3:term+=ir.C(i,L+J)*B(i,U)
                    if c+a<=4 and d+a==1:term+=fh.P(i,L+J)*(M(i)-H.h(i,k)/2)
                    V+=term*F(fac(c+a)*fac(d+a)*ir.mul(T),ir.mul(L)*ir.mul(R)*ir.mul(J)*prod(q[j]for j in J))
        return V
    return E,exact

def chosen(k):
    i=(1,0,0);j=(1,-1,0);o=H.O
    return [(i,neg(i),k),(o,o,k),(j,neg(j),k,o),
            (j,neg(j),k,i,neg(i)),(k,o,o,o,o,o),(k,j,neg(j),i,neg(i),o)]

def coefficients():
    stats={}
    with library()as dll:
        Z=ordered()
        for cam,k in [('A',modes['a']),('B',modes['e'])]:
            lab=cam+str(K[k]);E,exact=checker(cam,k)
            fields=signed(Z[k],k,cam)
            m,f,h,lin,nrows,ne,N=fields
            setrow(dll,k,fields)
            assert lin==E((k,))
            assert all(E(T)==x for T,x in ne.items())
            vals=[]
            for T in chosen(k):
                p=exact(T);r=(ct.c_int64*2)()
                w=bytes(fh.index[y]for y in T)
                assert not dll.inspect(fh.index[k],w,len(T),r)
                x,s=r[:]
                assert s==ir.count(T) and abs(x-p*co.scale)<=s
                vals.append([w.hex(),x,s,p*co.scale//1])
            stats[lab]=vals
            print(lab,'signed rows verified',flush=True)
    return stats

def test_norm():
    p=fh.read('density_hodge_product/bins')
    Z=fh.read('density_hodge_product/checked')
    n={tuple(i):s for d in p['bins']for a in d for i,v,s in a}
    b=[[{tuple(i):F(v,m*p['scale']**2*comb(d,j))for i,v,m in a}for j,a in enumerate(r)]for d,r in enumerate(p['bins'])]
    m=co.four.fourth(b,n)
    v=[F(Z['gaussian2'])**2]+list(map(F,Z['variance']))
    assert len(m)==len(v)==13
    exact=sum(fac(d)*row[0][H.O]for d,row in enumerate(b))
    assert v[0]>=exact**2 and all(x<=y for x,y in zip(m[1:],v[1:]))
    # Non-increasing perturbations of the moment upper inputs are unnecessary.
    y=co.four.transfer(b,co.four.transfer(b,[sq(x)for x in v]))
    assert X4()**4>=sum(v)+sigma*sq(sum(t*t for t in y))

if __name__=='__main__':
    test_norm()
    count()
    data=coefficients()
    p=here_l/'audit.json'
    if '--store'in sys.argv:
        with p.open('x')as t:json.dump(data,t,indent=1);t.write('\n')
    else:assert json.loads(p.read_bytes())==data
