"""Single-mode Wick comparison for forward polynomial and reverse Hodge remainder."""
from static_mom import *
from weighted import split,read,rt
from history import semigroup,indices,sized
from collections import defaultdict
@lru_cache(None)
def pairmom(d,n):
    # graph contraction moments E He_d(N)^(2n)
    b={0:1}
    for _ in range(2*n):
        a=defaultdict(int)
        for i,v in b.items():
            for j in range(min(i,d)+1):
                a[i+d-2*j]+=v*comb(i,j)*comb(d,j)*factorial(j)
        b=a
    return b[0]

def cost_gauss(d,e):
    # fraction e of Holder for squared variable
    if not d:return F(1)
    n=ceil(1/e)
    assert n<=10
    t=1-(n-1)*e
    return up(pairmom(d,n),t/2)*up(pairmom(d,n-1),(e-t)/2)

def diff(h,x,y=(0,0,0)):
    return tuple(p-q-r for p,q,r in zip(h,x,y))
@lru_cache(None)
def coeff(K,kind):
    h=next(x for x,y in grid.items() if y==K)
    q=K+mass
    m=defaultdict(Counter)
    # m[d,l] stores sum of kernel squares after Gaussian whitening by shell sum of d W legs
    if kind=='R':
        c=F('1.974')-F('.824')**2/2-sum(1/(mass+j) for j in grid.values())/2
        m[0,1][0]=c*c/q
        m[1,0][K]=c*c
        for x,i in grid.items():
            for y,j in grid.items():
                k=grid.get(diff(h,x,y))
                if k is None:continue
                z=F(1,36)/(mass+k)
                m[0,3][0]+=z/(mass+i)/(mass+j)
                m[1,2][i]+=9*z/(mass+j)
                m[2,1][i+j]+=9*z
    for x,i in grid.items():
        j=grid.get(diff(h,x))
        if j is None:continue
        u=((i-K)*(mass+i)+(j-K)*(mass+j))/(50*(3*mass+i+j+K))
        if kind=='R':u=-F('.412')+F(i+j-K,100)-2*u
        m[0,2][0]+=u*u/(mass+i)/(mass+j)
        m[1,1][i]+=4*u*u/(mass+j)
        m[2,0][i,j]=u*u
    # cubic W^3 treated with the convolution estimate |(W^3)_i|<=s^2 ||W||_1.
    return m

@lru_cache(None)
def normpart(k,kind,d,l,r,eps):
    m=coeff(k,kind)[d,l]
    if not d:return rt(m[0])
    b=F(2*d)/r
    # weight (eps+mean K)^b . In d=2,l=0 take the operator norm.
    if (d,l)==(2,0):
        obj=max(v*up(1/((eps+i)*(eps+j)),b/2) for (i,j),v in m.items())
    else:
        obj=sum(v*up(1/(eps+F(i,d)),b) for i,v in m.items())
    return rt(obj)*up(joint(r,eps),F(d)/r)
@lru_cache(None)
def options(K,kind,d,l,p):
    if d==0:
        return normpart(K,kind,d,l,None,None)*cost_gauss(l,F(2)/p)
    low=p*d
    rr={low,F('4.8'),F(120,19),*map(F,range(2,15))}
    values=[]
    for r in rr:
        if r<low or r>14:continue
        share=F(2)/p-F(2*d)/r
        if l and share<F(1,10):continue
        v=min(normpart(K,kind,d,l,r,eps) for eps in (F('.1'),F(1)))
        values.append(v*cost_gauss(l,share))
    return min(values)
@lru_cache(None)
def cubic(p):
    r=3*p
    # |W^3| <= s^2 sqrt(T+eps*s^2) sqrt(sum 1/(K+eps))
    return min(rt(sum(1/(k+eps) for k in grid.values()))/6*
               up(81+eps,F(1,2)-1/p)*up(joint(r,eps),1/p)
               for eps in (F('.1'),F(1)))
@lru_cache(None)
def normp(K,kind,p):
    v=sum(options(K,kind,d,l,p) for d,l in coeff(K,kind))
    if kind=='R':v+=cubic(p)
    return v

def run():
    base=read('six_defect/lyap_price.json')
    M={int(k):F(y) for k,y in base['U'].items()}
    res={}
    for k in indices:
        n=sized[k]
        v4=F(2010,2*n)/(1+F('.165')*k)
        t2=F('.24386')**2/n
        u4=normp(k,'U',F(4))
        t4=(rt(rt(v4))+u4)**4
        ts=[split(j,t2,t4,M) for j in range(4)]
        def wt(kind,j):
            if not j:return normp(k,kind,F(2))
            return min(normp(k,kind,F(2*m,m-j))*up(M[m],F(j,2*m))
                       for m in range(2*j,13))
        uu=[wt('U',j) for j in range(4)]
        rr=[wt('R',j) for j in range(4)]
        vv=[min((rt(t)+u)**2,F(base['mode'][str(k)][j]['upper']))
            for j,(t,u) in enumerate(zip(ts,uu))]
        dr=[(r+2*rt(t))**2 for r,t in zip(rr,ts)]
        history=[]
        for row in base['history'][str(k)]:
            l=row['l'];x=F(row['legs'])
            history.append(dict(l=l,velocity_history=out(rt(semigroup(l,vv))*x),
                            reverse_history=out(rt(semigroup(l,dr))*x)))
        res[k]=dict(Uf_L4=out(u4),T4=out(t4),T2_weighted=list(map(out,ts)),
                    Uf_rms_weighted=list(map(out,uu)),R_rms_weighted=list(map(out,rr)),
                    v2_weighted=list(map(out,vv)),Dm2_weighted=list(map(out,dr)),history=history)
    return res
if __name__=='__main__':print(json.dumps(run(),indent=2))
