"""Incidence shapes of the four raw uniform modes on the nonnegative exposure interval."""
from tree import *
from identity import pairs0,nonzero,branches
Z=m
pal=tuple(sorted(legs))
code={k:i for i,k in enumerate(nonzero)}
def partitions(n):
    # n counts the drift and contact vertices strictly to the right of x.
    wt=defaultdict(Counter)
    for T,w in weights().items():
        for p in range(max(T)):
            E=tuple(sorted((k,max(0,t))for k,t in zip(legs,T) if t<=p))
            U=-sum(abs(t-p)*q(k)for t,k in zip(T,legs))
            V=sum((1 if t>p else -1)*q(k)for t,k in zip(T,legs))
            for low in combinations_with_replacement(range(max(T)-p),n):
                prior=max(T)
                gen=[]
                for d in reversed((0,*low)):
                    gen.append(tuple(sorted(k for k,v in zip(legs,T)if d+p<v<=prior)))
                    prior=p+d
                wt[tuple(gen)][p,E,low,U,V]+=w
    return {g:trim(tab)for g,tab in wt.items()if any(tab.values())}
def tables():
    tab=schedules()
    # s = single split to 2; G = nonzero to 3 or 0 to 0,p,-p; b = two split vertices
    tab['5']=sorted(set(permutations(('S2','P3','P3')))|set(permutations(('S3','P2','P3'))))
    for stem0,row in [('g',('G','P3','P3')),('b',('S3','S3','P3'))]:
        tab['6'+stem0]=sorted(set(permutations(row)))
        tab['4'+stem0]=sorted(x for x in set(permutations((*row,'C')))
            if x[-1]!='C'and set(x[:x.index('C')])&{'G','S3'})
    return tab
@cache
def threes(x):
    return [(u,v,r)for u in nonzero for v in nonzero if u<=v and
            (r:=total([x,neg(u),neg(v)]))in code and v<=r]
@cache
def general(a,z,e):
    if e in ('P1','P2','P3','O'):return events(a,z,e)
    assert e in ('S3','S2','G')
    row=[]
    if e=='G':
        if z:
            for p,v in pairs0:
                row.append((tuple(sorted(a+(p,v))),z,2*q(p),F(-z)))
        for i,x in enumerate(a):
            for y in threes(x):
                w=-F(1,prod(fac(n)for n in Counter(y).values()))
                row.append((replace(a,(i,),y),z,sum(map(q,y))-q(x),w))
    else:
        for i,x in enumerate(a):
            for y in branches(x):
                w=(-beta-F(9,25)*dot(*y)if e=='S2'else F(-1))/(1+(y[0]==y[1]))
                t=int(e=='S3')
                row.append((replace(a,(i,),y),z+t,sum(map(q,y))+t*m-q(x),w))
    return row
def contact(a,z):
    for i,x in enumerate(a):
        for j in range(i+1,len(a)):
            if a[j]==neg(x):yield replace(a,(i,j),()),z,-2*q(x),F(2)
def enumerate_general(sequence,arrivals):
    def kernel(i,A,z,fee,r):
        a=tuple(sorted(A+arrivals[i]))
        code=sequence[i]
        if code=='C':rows=contact(a,z)
        elif code in ('P1','P2','P3','O'):
            if code=='P1':rows=[(a,z,0,lin*(len(a)+z))]
            if code=='P2':rows=[(a,z+1,m,-beta*F(2*len(a)+z,2))]
            if code=='P3':rows=[(a,z+2,2*m,-F(3*len(a)+z,6))]
            if code=='O':rows=[(a,z-2,-2*m,F(z*(z-1)))]if z>=2 else []
        else:rows=general(a,z,code)
        for b,y,q0,v in rows:
            if not v:continue
            if i+1==len(sequence):
                assert y==4
                yield b,r,v*fee
            else:yield from kernel(i+1,b,y,v*fee,(*r,q0))
    return kernel(0,(),0,F(1),())
def incidence(name,tab,g):
    # Each rate list uses the common age y of x. Group split coincidences
    # only if both the rate list and the surviving nonzero words agree.
    y=defaultdict(Counter)
    simple=name in ('2','3','4linear','4quadratic','4uniform')
    for seq in tab:
        assert len(seq)==len(g)
        for a,r,w in (trace(seq,g)if simple else enumerate_general(seq,g)):
            y[r][a]+=w
    return y
def scan():
    pat={n:partitions(n)for n in (2,3,4)}
    print('arrival',[(n,len(t),sum(map(len,t.values())))for n,t in pat.items()])
    for name,tab in tables().items():
        n=len(tab[0])-1
        B=set();Y=Counter()
        for g,prior in pat[n].items():
            if sum(map(len,g))+int(name[0])<=4:continue
            C=incidence(name,tab,g)
            Y['rows']+=len(C)
            Y['cols']+=sum(map(len,C.values()))
            B.update(a for row in C.values()for a in row)
        print(name,len(tab),Y,len(B),general.cache_info(),flush=True)
if __name__=='__main__':scan()
