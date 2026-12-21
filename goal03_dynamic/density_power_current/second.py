"""One Hodge step, deterministic screen. All amplitudes scaled by 1e6."""
from wedge import *
from curvature import curl
from math import factorial as fac, comb
from collections import defaultdict
q=[x/500 for x in c.q]
s=[1/r for r in q]
def weight(R):return c.mul(R)*prod(s[i] for i in R)
def sort(R):return bytes(sorted(R))
def oriented_P(name):
    links=linked(name)
    i,_,j,_=words(name)
    L=q[i]+q[j]
    for k in (0,1):
        for out in sorted(set(t[k] for t in links)):
            for u in [out,122-out]:
                p=Counter()
                for a in (t[1-k]for t in links if t[k]==out):
                    for m in (a,122-a):
                        R=bytes([u,122-m])
                        for l in range(3):
                            for I in combinations(range(2),l):
                                A=c.without(R,I);C=bytes(R[i]for i in I)
                                for r in range(4-l):
                                    for U,z in c.vertex(m,C,r):p[sort(A+U)]+=z
                yield u,{R:(2*k-1)*1e6*(z/c.B)/(len(links)*L)for R,z in p.items()if z}
def hodge(name):
    row=defaultdict(Counter);curve=Counter();energy=Counter()
    for j,P in oriented_P(name):
        if c.first[j]==j:
            o=c.orbit(bytes([j]))
            energy[j]=o*sum(x*x*weight(R) for R,x in P.items())
        for R,x in P.items():
            den=q[j]+sum(q[i]for i in R)
            for a,r in Counter(R).items():
                if c.first[j]!=j and c.first[122-a]!=122-a:continue
                I=R.replace(bytes([a]),b'',1)
                v=x*r/den
                if c.first[j]==j:
                    row[j][a,I]+=v
                    t=c.ix.get(c.w[a]-c.w[j])
                    if t is not None:
                        g=.04*(q[a]-q[j])*v*o
                        b=bytes([t]);w=bytes([122-t])
                        curve[c.canon(I+b)]+=g
                        if w in I:curve[c.canon(I.replace(w,b'',1))]+=g*s[t]*I.count(w)
                if c.first[122-a]==122-a:row[122-a][122-j,I]-=v
    return row,curve,energy
@cache
def collisions(code,m):
    return [(sum(q[i]for i in I),prod(s[i]for i in I)*k)for I,k in c.replacement(code,m)]
@cache
def summ2(code):
    x=collisions(code,2)
    return sum(b for a,b in x),sum(a*b for a,b in x),sum(a*a*b for a,b in x)
@cache
def summ3(code):
    idx=c.ix
    return sum(s[i]*s[j]*s[h] for i in range(123)for j in range(123)
                  if (h:=idx.get(code-c.w[i]-c.w[j])) is not None)
def shrink(j,K):
    # Unordered I, ordered free V of the force D_a, assembled before taking norms.
    small=Counter()
    large2=defaultdict(lambda:[0.,0.])
    large3=Counter()
    for (a,I),x in K.items():
        if not x:continue
        assert c.w[j]-c.w[a]==sum(c.w[h]for h in I)
        for l in range(1+min(len(I),3)):
            for B in combinations(range(len(I)),l):
                G=c.without(I,B);u=c.w[j]-sum(c.w[h]for h in G)
                b=prod(s[I[i]]for i in B)*x
                v=sum(q[I[i]]for i in B)
                if not u:
                    d=[float(c.S.bias),float(c.S.lin),(.01*(v-q[a]-2.974)-.412),-1/6][l]
                    small[G]+=b*d*fac(l)
                if l<3 and (i:=c.ix.get(u)) is not None:
                    d=[float(c.S.lin),(.01*(v+q[i]-q[a]-2.974)-.412),-1/6][l]
                    small[sort(G+bytes([i]))]+=b*d*fac(l+1)
                if l<=1:
                    field=large2[G]
                    if l==0:
                        field[0]+=b*(-.01*(q[a]+2.974)-.412)
                        field[1]+=.01*b
                    else:field[0]-=.5*b
                if l==0:large3[G]-=b/6
    costs=Counter()
    for G,y in small.items():costs[0,len(G)]+=y*y*weight(G)
    for G,(a,b)in large2.items():
        A,B,C=summ2(c.w[j]-sum(c.w[h]for h in G))
        costs[2,len(G)+2]+=comb(len(G)+2,2)*2*weight(G)*(A*a*a+2*B*a*b+C*b*b)
    for G,x in large3.items():
        costs[3,len(G)+3]+=comb(len(G)+3,3)*6*weight(G)*x*x*summ3(c.w[j]-sum(c.w[h]for h in G))
    return costs,small,large2,large3
def evaluate(name):
    row,curve,energy=hodge(name)
    n=Counter()
    for j,k in row.items():
        z,*_=shrink(j,k)
        for a,r in z.items():n[a]+=r*c.orbit(bytes([j]))
    norm=[sum(sqrt(n[k,d]) for k in [0,2,3])for d in range(8)]
    H,w,rates,X=basis()
    phi=curl(name)
    source={h:float(phi.get(h,0))+x for h,x in curve.items()}
    source.update({h:float(x)for h,x in phi.items()if h not in curve})
    b=np.array([w[i]*source.get(h,0)for i,h in enumerate(H)])
    v,A=vectors(5)
    y,info=st.r.gmres(A,b[1:],rtol=1e-13,atol=0.,restart=25,maxiter=10);assert info==0
    r=1./(w[1:]*rates[1:])
    lift=st.r.high({h:round(x*st.grid) for h,x in zip(H[1:],r*y)})
    return dict(energy=sum(energy.values())**.5,second_rows=sum(map(len,row.values())),
                center=float(v@b),base=float(v@np.array([w[i]*float(phi.get(h,0))for i,h in enumerate(H)])),
                lift={str(k):float(a)for k,a in lift.items()},norm=norm,second=sum(t*t for t in norm)**.5)
if __name__=='__main__':
    for label in sys.argv[1:]or pairs[:4]:
        print(label,json.dumps(evaluate(label)),flush=True)
