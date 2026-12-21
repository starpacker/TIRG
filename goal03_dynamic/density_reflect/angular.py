"""Sum over the post-reflection marker inside the removed set before bounding.
All charges conditional on the supplied exploratory energies."""
from channels import *
from collections import defaultdict
from itertools import combinations_with_replacement
from functools import cache
from math import comb,factorial as fac,prod,isqrt
@cache
def tuples(p,h,c,second=False):
    # h legs, c live. count ordered tuples over the ball summing to p.
    if h==0:return {(0,0):F(not sq(p))}
    r=Counter()
    if not c:
        if not sq(p):r[0,0]=q0**(-h)
    elif c<4:
        for W in combinations_with_replacement([v for v in ball if sq(v)],c-1):
            rem=p
            for x in W:rem=add(rem,neg(x))
            if rem not in Q or not sq(rem)or(W and rem<W[-1]):continue
            y=W+(rem,)
            coef=fac(c)//prod(fac(v)for v in Counter(y).values())
            e=sum(sq(t)for t in y)
            a=sum(sq(t)**2 for t in y)if second else 0
            r[e,a]+=coef*comb(h,c)/(q0**(h-c)*prod(Q[i]for i in y))
    else:
        assert not second and not sq(p) and h==4
        for b,xx in nonzero(2).items():
            for u,x in xx.items():
                for v,y in xx.items():r[u+v,0]+=x*y
    return {k:v for k,v in r.items()if v}
@cache
def block(d,s,Z,t,c,kappa):
    # C=U (+ camera marker if Z=0). J generated with momentum p.
    v=d-s
    stats=defaultdict(Counter)
    for p,tr in nonzero(t).items():
        if p!=rep(p):continue
        factor=F(comb(v,t))/q0**(v-t)
        for i in ball:
            if sq(i)!=kappa:continue
            key=(p,0)
            if Z:
                if rep(i)!=i:continue
                # fixed i, p runs in the orbit. Use the weakest lower bound
                # on surviving energy, independent of their relative angle.
                rem=p
            else:rem=rep(add(p,neg(i)))
            for (u,r),x in tuples(rem,s+Z,c,d==2).items():
                for b,y in tr.items():stats[p][u,r,b]+=x*y*factor
    return stats
@cache
def coeff(d,s,Z,e,r,b,kappa):
    LC=rate(1+s,e)
    if d==2:
        c=F(-412+90*(e+b),1000)
        f=c-F(18,100)*kappa
        t=LC*c-F(18,100)*(q0*e+9*r)
    else:
        f={0:constant,1:lin,3:-F(1,6)}[d]
        t=LC*f
    return 2*t,(0 if Z else f)
def assemble(E,m,n):
    for d in range(4):
        for s in range(d+1):
            if n!=m+d-2*s:continue
            v=d-s
            for Z in range(2):
                ell=m-s-Z
                common=scale(m,d,s)*(F(m-s,s+1)**2 if Z else 1)
                for kappa in [1,2,5]:
                    ic=next(i for i in ball if sq(i)==kappa and i==rep(i))
                    cost=common*(q2(kappa) if Z else 1)
                    for c,t in product(range(s+Z+1),range(v+1)):
                        for p,values in block(d,s,Z,t,c,kappa).items():
                            def lower(x):
                                if Z:
                                    e=minenergy(x,tuple(a-b for a,b in zip(p,ic)))
                                else:e=minenergy(x,p)
                                e=max(e,x)
                                return e+(sq(p)+kappa*Z-e)%2
                            bins=defaultdict(Counter)
                            for (u,r,b),y in values.items():
                                e=u+kappa*(1-Z)
                                r2=r+kappa*kappa*(1-Z)
                                T,F0=coeff(d,s,Z,e,r2,b,kappa)
                                a=bins[u,b]
                                a[0]+=T*T*y
                                a[1]+=2*T*F0*y
                                a[2]+=F0*F0*y
                            for x in range(ell+1):
                                j=1+x+c;g=x+t+Z
                                k0=cost*F(comb(s+Z,c)*comb(ell,x),comb(m,x+c))*F(comb(v,t)*comb(ell,x),comb(n,g))
                                for h in range(lower(x),9*x+1,2):
                                    for (u,b),r in bins.items():
                                        K=h+u+kappa
                                        key=(m,j,K,kappa)
                                        if key not in E:continue
                                        L=rate(m+1,K)
                                        b1=h+b+kappa*Z
                                        val=(r[0]/L**2-r[1]/L+r[2])*k0/rate(n,b1)
                                        if not val:continue
                                        assert val>0
                                        w=isqrt(val*GRID**2//1)+1
                                        yield key,(g,b1),(d,Z,c),(m,d,Z,t),(h,p),(h,p,kappa*Z),w
class Angular(Channels):
    def __init__(self,E,n):
        A={};C={};I={};G={};B={};O={}
        rows=[];cols=[];vals=[]
        for m in sorted({g[0]for g in E}):
            for a,g,c,t,hp,ht,w in assemble(E,m,n):
                s=A.setdefault(a,len(A))
                l=C.setdefault((2*s+1,c),len(C))
                i=I.setdefault((l,hp),len(I))
                u=G.setdefault(g,len(G))
                r=B.setdefault((u,t),len(B))
                o=O.setdefault((r,ht),len(O))
                rows.append(i);cols.append(o);vals.append(w)
        self.A=A
        self.E=[E[g] for g in A]
        self.cap=[F()]*len(A)
        self.cx=np.array([q[0]for q in C])
        self.ix=np.array([q[0]for q in I])
        self.by=np.array([q[0]for q in B])
        self.oy=np.array([q[0]for q in O])
        self.rows=rows;self.cols=cols;self.vals=vals
def high():
    E=Counter()
    for sym,kappa,n in [('a',1,6),('c',5,24),('d',2,12)]:
        def load(a):
            return json.loads((here.parent/'density_insert'/(a+'_'+sym+'.json')).read_bytes(),parse_float=F)['bins']
        for b,m,j,K,w in load('pure'):
            if m>=6 and (b==3 or m>=8):E[m,j,K,kappa]+=root(w)
        for a in ('small','pairs'):
            for m,j,K,w in load(a):
                if m>=6:E[m,j,K,kappa]+=root(w)
        for k in E:
            if k[-1]==kappa:E[k]=E[k]**2/n
    C=Counter()
    for (m,j,K,k),v in E.items():C[m,j,K]+=v
    old,_=data()
    assert set(C)=={k for k in old if k[0]>=6}
    assert max(abs(v-old[k])for k,v in C.items())<F(1,10**12)
    return E
def run():
    E=high()
    ans={}
    for n in range(3,13):
        a=Angular(E,n)
        x=a.trial(15)
        y=root(a.verify(x))
        print(n,len(x),len(a.vals),ceil6(y),flush=True)
        ans[str(n)]=ceil6(y)
    return ans
if __name__=='__main__':
    target=here/'angular.json'
    ans=run()
    if '--store'in sys.argv:
        with target.open('x',encoding='ascii')as f:json.dump(ans,f,indent=1);f.write('\n')
    elif target.exists():
        old=json.loads(target.read_bytes())
        assert all(abs(F(v)-F(old[k]))<F(1,10**7)for k,v in ans.items())
