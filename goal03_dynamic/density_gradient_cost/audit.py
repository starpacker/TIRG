"""Direct support generation and exact real/circular polynomial check."""
from gradient import *
from itertools import combinations_with_replacement as cw
def full(k):
    num=Counter();energy=Counter()
    for n in range(1,5):
        for prefix in cw(vectors,n-1):
            last=tuple(k[j]-sum(a[j]for a in prefix)for j in range(3))
            if last not in hd.K or (prefix and last<prefix[-1]):continue
            I=prefix+(last,);num[n]+=1
            f=P(k,I)
            if n==1:d=hd.e1
            if n==2:
                a,b=I
                t=F(hd.K[a]+hd.K[b]-hd.K[k],100)-hd.b/2
                d=t-hd.q[a]*hd.h(a,k)-hd.q[b]*hd.h(b,k)
            if n==3:d=F(-1,6)
            if n==4:d=F()
            v=fac(n)**2*sum(hd.q[i] for i in I)/(prod(fac(j)for j in Counter(I).values())*prod(hd.q[i]for i in I))
            energy['G',n]+=v*(d+2*f)**2
            energy['P',n]+=v*f**2
    data=json.loads((place/'checked.json').read_bytes())[str(hd.K[k])]
    assert [num[n]for n in range(1,5)]==data['input_words']
    radii=[]
    for tag in ('G','P'):
        for n in range(1,5):
            e=F(data[tag]['by'][n-1])-energy[tag,n]
            assert 0<=e<F('1e-20'),(tag,n,float(energy[tag,n]),data[tag]['by'][n-1],float(e))
            radii.append(float(e))
    slots.cache_clear()
    print('mode',k,'words',sum(num.values()),'largest gap',max(radii),flush=True)
def times(A,B):
    C=Counter()
    for (i,j),x in A.items():
        for (u,v),y in B.items():C[i+u,j+v]+=x*y
    return C
def toy():
    # Unit total momentum. Y has k=1 unit complex variance, X real standard at zero.
    # f=aY+bYX+c:Y²Ybar:+d:YX³:.  The ordinary variables are X and R=|Y|².
    a,b,c,d=map(F,['.6','-.4','.8','.17'])
    one={(0,0):a-2*c,(1,0):b-3*d,(0,1):2*c,(3,0):d}
    zero={(0,0):b-3*d,(2,0):3*d}
    V=times(one,one)
    V.update(times(times(zero,zero),{(0,1):1}));V[0,2]+=c*c
    B=[[Counter()for _ in range(n+1)] for n in range(4)]
    for H,t in [((1,),a),((1,0),b),((1,1,-1),c),((1,0,0,0),d)]:
        for i in set(H):
            S=list(H);S.remove(i);n=len(S)
            z=(H.count(i)*t)**2*prod(fac(m)for m in Counter(S).values())/fac(n)
            for l in range(n+1):
                for sub in combinations(S,l):B[n][l][sum(sub)]+=z/comb(n,l)
    price=budget(B)['moments']
    Q=Counter({(0,0):F(1)})
    ratio=[]
    for p in range(1,33):
        Q=times(Q,V)
        e=sum(x*fac(j)*fac(i)/(fac(i//2)*2**(i//2))for (i,j),x in Q.items()if i%2==0)
        assert 0<e<=F(price[str(2*p)])
        ratio.append(float(e/F(price[str(2*p)])))
    print('toy',ratio[0],ratio[1],ratio[-1])
if __name__=='__main__':
    toy()
    for v in modes:full(v)
