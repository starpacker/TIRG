"""Mark one distinguished Gaussian contraction for D dot grad H^j h."""
from receipt import save
from rates import *
from math import lcm
import resolve as r
den=lcm(l.den,1500)
H3={w:v*(den//l.den) for w,v in l.k3.items()}
def d3(i,j,k):
    # Output-shell i, inputs j,k. This is D_i^{(2)} divided by 3.
    return (5*(j+k-i)-206)*(den//1500)
assert all(sum((l.q(i)*d3(i,j,k) for i,j,k in [(x,y,z),(y,x,z),(z,x,y)]),F())==H3[x,y,z]*l.rate((x,y,z))
           for x,y,z in l.k3)
@cache
def table(size,h,other,mark):
    # h ordinary implicit h3 factors, other implicit d3 with a single
    # output leg outside this edge, mark=0,1,2 for no mark, ordinary
    # rate mark, or oriented drift mark carried inside this edge.
    c=h+other+int(mark==2)
    if c==0:return moments(size,0) if not mark else {i:z[1:] for i,z in moments(size,0).items()}
    assert 2<=size<=3 and not (size==3 and other)
    tab={}
    for i,x in P.items():
        for j,y in P.items():
            p=i+j
            if p not in P:continue
            a,b,g=l.xyz[i],l.xyz[j],l.xyz[p]
            u,v,w=energy(i),energy(j),energy(p)
            m=x*y*H3[a,b,g]**h*d3(g,a,b)**other
            if size==3:m*=P[p]
            e=u+v+(w if size==3 else 0)
            if mark==1:m*=e
            elif mark==2:m*=u*d3(a,b,g)+v*d3(b,a,g)+(w*d3(g,a,b) if size==3 else 0)
            z=tab.setdefault(p if size==2 else 0,[0]*6)
            for k in range(6):
                z[k]+=m
                m*=e
    assert all(tab[-p]==tab[p]==tab[rep(p)] for p in tab)
    return tab

def powers(n,paired):
    if n==3:return [(int(paired<0),i,j) for i in range(3) for j in range(4)]
    if paired>0:return [(0,i,0,j) for i in range(3) for j in range(i,3)]
    return [(int(paired<0),i,1,j) for i in range(3) for j in range(3)]

@cache
def edge_powers(n,paired,perm,multi):
    d=len(perm)
    terms={}
    for k in powers(n,paired):
        choices=[(i,)+tuple(d+j for j,e in enumerate(multi) if i in e) for i in range(d)]
        q=Counter()
        for a in product(*(choices[i] for i,r0 in zip(perm,k) for _ in range(r0))):
            q[tuple(a.count(i) for i in range(d+len(multi)))]+=1
        terms[k]=[(a[:d],a[d:],w) for a,w in q.items()]
    return terms

def marked_graph(key,n):
    ds=l.degrees(key)
    tab={};multi={};cub={};implicit=set()
    for e,size in zip(edges,key):
        if not size:continue
        if size>=2:
            c={i for i in e if ds[i]==3}
            assert not c&implicit
            cub[e]=c
            implicit.update(c)
            multi[e]=size
            tab[e]=moments(size,len(c))
        else:tab[e]=P
    single=tuple(e for e in tab if e not in multi)
    explicit={i for i in range(n) if ds[i]==3 and i not in implicit}
    grouped={}
    for weight,vals in flows(tab):
        label=tuple(rep(vals[e]) for e in multi)
        simple=tuple(l.xyz[vals[e]] for e in single)
        grouped.setdefault(label,Counter())[simple]+=weight*prod(P[vals[e]] for e in single)
    pref=F(prod(fac(k) for k in ds),prod(fac(z) for z in key)*l.D**sum(key)*den**ds.count(3)*fac(n))
    pref*=prod(l.hq[i] for i in ds if i!=3)
    result=Counter()
    roles=[]
    for paired in range(-1,n-2):
        for perm in permutations(range(n)):
            marks={perm[i]:tuple(sorted(perm[i:i+2])) for i in range(0,2+2*paired,2)}
            if not all(e in tab for e in marks.values()):continue
            mt=[]
            for e,size in multi.items():
                h=sum(i not in marks for i in cub[e])
                other=sum(i in marks and marks[i]!=e for i in cub[e])
                mark=(1+int(h+other<len(cub[e])) if e in marks.values() else 0)
                mt.append(table(size,h,other,mark))
            ex=tuple(sorted((i,marks[i]) for i in explicit if i in marks))
            sm=tuple(sorted(e for e in marks.values() if e in single))
            a=edge_powers(n,paired,perm,tuple(multi))
            roles.append((paired,mt,(ex,sm),a,ds[perm[1]],ds[perm[-1]]))
    tv={i for paired,mt,key,a,x,y in roles for row in a.values() for i,j,w in row}
    exs={key for paired,mt,key,a,x,y in roles}
    for label,weights in grouped.items():
        T={key:Counter() for key in exs}
        for simple,wt in weights.items():
            s=dict(zip(single,simple))
            t=tuple(sum(500*x+1487 for e,x in s.items() if i in e) for i in range(n))
            base={i:prod(v**r for v,r in zip(t,i)) for i in tv}
            costs={}
            for i in explicit:
                k=tuple(x for e,x in s.items() if i in e)
                costs[i,None]=H3[k]
                for e,x in s.items():
                    if i in e:costs[i,e]=d3(x,0,sum(k)-x)
            for ex,sm in exs:
                m=dict(ex)
                z=wt*prod(500*s[e]+1487 for e in sm)*prod(costs[i,m.get(i)] for i in explicit)
                dst=T[ex,sm]
                for i,w in base.items():dst[i]+=w*z
        for paired,mt,key,a,x,y in roles:
            tab_e=[m[p] for m,p in zip(mt,label)]
            E={j:prod(T[r] for T,r in zip(tab_e,j)) for row in a.values() for i,j,w in row}
            X=T[key]
            for k,row in a.items():
                result[n,paired,k,x,y]+=sum(w*X[i]*E[j] for i,j,w in row)
    return {(n,p,k,x,y):pref*F(w,500**(sum(k)+1+p)) for (n,p,k,x,y),w in result.items()}

def all_marks():
    S=Counter()
    for n in (3,4):
        for key,cnt in graph_keys(n).items():
            for k,w in marked_graph(key,n).items():S[k]+=cnt*w
    blocks={str(n)+str(p+1)+str(k[1])+str(k[-1])+str(x)+str(y):str(w) for (n,p,k,x,y),w in sorted(S.items())}
    agg=Counter()
    for (n,p,k,x,y),w in S.items():agg[n,p,k]+=w
    for (n,p,k),w in agg.items():
        if p<0:assert w==r.moment(k)
    S={k:v for k,v in agg.items() if k[1]>=0}
    save('blocks.json',blocks)
    def get(n,p,i,j):return S[n,p,(0,i,j) if n==3 else (0,i,0 if p else 1,j)]
    assert 2*get(3,0,0,0)==r.moment((0,0,1))
    assert get(4,0,0,1)+2*get(4,0,1,0)==r.moment((0,1,1,1))
    assert 2*get(4,0,1,1)+get(4,0,1,1)==r.moment((1,1,1,1))
    for i in range(3):
        for j in range(3):assert get(3,0,i,j)+get(3,0,j,i)==r.moment((1,i,j))
    return {str(n)+str(p)+str(k[1])+str(k[-1]):str(w) for (n,p,k),w in sorted(S.items())}
if __name__=='__main__':
    S=all_marks()
    print({k:float(F(w)) for k,w in S.items()})
    save('marks.json',S)
