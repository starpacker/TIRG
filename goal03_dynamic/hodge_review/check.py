"""Independent audit. Uses only standard library, exact rationals and upper roots.
No import of flow.py, mixed/check.py or any other local module."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations,product,combinations_with_replacement
from math import prod,factorial as fac,isqrt,ceil
from pathlib import Path
import json
assert __debug__
home=Path(__file__).resolve().parent
parent=home.parent
result=json.loads((parent/'hodge'/'flow.json').read_bytes())
ball=[v for v in product(range(-3,4),repeat=3) if sum(t*t for t in v)<=9]
idx={v:i for i,v in enumerate(ball)}
ix=range(123)
assert len(ball)==123
K=[9*sum(y*y for y in v) for v in ball]
b=F('.824')
q=[F('2.974')+z for z in K]
neg=[idx[-x,-y,-z] for x,y,z in ball]
pair=[[idx.get(tuple(x+y for x,y in zip(i,j))) for j in ball] for i in ball]
rot=[[idx[tuple(s[i]*v[p[i]] for i in range(3))] for v in ball]
     for p in permutations(range(3)) for s in product([-1,1],repeat=3)]
prec=10**36
def rt(x):
    assert x>=0
    return F(isqrt(ceil(x*prec*prec)-1)+1,prec) if x else F()
def fmt(x,up=True):
    v=x*10**22
    n=ceil(v) if up else v//1
    return ('-' if n<0 else '')+str(abs(n)//10**22)+'.'+str(abs(n)%10**22).zfill(22)
def mult(M):return prod(fac(t) for t in Counter(M).values())
def word(M):return tuple(sorted(M))
def active(i,j):
    return -F(9,50)*sum(a*c for a,c in zip(ball[i],ball[j]))
def assemble(weight=None):
    # Get U by projecting the real active drift. Triangles are in all orientations.
    out=defaultdict(list)
    w=Counter()
    count=0
    for i,j in combinations_with_replacement(ix,2):
        l=pair[i][j]
        if l is None:continue
        count+=1
        h=neg[l]
        s=q[i]+q[j]+q[h]
        avg=(q[i]*active(j,h)+q[j]*active(i,h)+q[h]*active(i,j))/s
        a,c,d=(active(i,j)-avg,active(j,h)-avg,active(h,i)-avg)
        assert a*q[h]+c*q[i]+d*q[j]==0
        assert 2*(a-c)==F(K[i]-K[h],25)
        assert 2*(a-d)==F(K[j]-K[h],25)
        assert a==((2*(a-c)/s)*q[i]+(2*(a-d)/s)*q[j])/2
        # H.dB = curl^2/rate on each unordered mode pair.
        w[h]+=(2*(d-c))**2/s
        if a:out[l].append((i,j,a*(2 if i!=j else 1)))
    # Multiply unordered Wick pairs in the actual output and opposite blocks.
    poly=Counter()
    for l in ix:
        for i,j,x in out[l]:
            for a,c,z in out[neg[l]]:
                v=x*z if weight is None else x*z*weight[l]
                poly[word([i,j,a,c])]+=v
                for p,r in [(a,c),(c,a)]:
                    if i==neg[p]:
                        poly[word([j,r])]+=v/q[i]
                        if j==neg[r]:poly[()]+=v/(q[i]*q[j])
                    if j==neg[p]:poly[word([i,r])]+=v/q[j]
    poly={k:v for k,v in poly.items() if v}
    if weight is None:
        assert poly[()]==sum(w[i]/q[i] for i in ix) and not w[61]
    a=[1+k+F('4.313')/2 for k in K]
    cmin=sum(w[i]/a[i] for i in ix)-F('1.631')/4*max(w[i]/a[i]**2 for i in ix)
    assert cmin>=F(result['c_lower'])
    rows=[]
    nwords=len(poly)
    while poly:
        M=next(iter(poly))
        images={word(g[i] for i in M) for g in rot}
        vals={poly.pop(L) for L in images}
        assert len(vals)==1
        rows.append((min(images),len(images),vals.pop()))
    if weight is None:
        assert len(rows)==result['terms']
    gamma=next(c for M,o,c in rows if not M)
    assert gamma<=F(result['gamma'])
    return rows,gamma,dict(pairs=count,words=nwords,orbits=len(rows),gamma=fmt(gamma),curl_min=fmt(cmin,False))

H=F('14.5')
D=[1+k-F('.0006')*k*k for k in K]
J=[D[i]-H/50*(F('1.1') if not K[i] else K[i]*(F('1.529')+F(10,11))) for i in ix]
assert min(J)>0
e0=sum(F(k,50)/r for k,r in zip(K,q))-b*(1+sum(1/r for r in q)/2)-b**3/6
e1=q[61]-1-(sum(1/r for r in q)+b*b)/2
@lru_cache(None)
def kernel(output,inp):
    # Inner product between Wick monomial and R_1. Inputs given by K labels.
    n=len(inp)
    if n>3:return F()
    if not n:
        assert not output
        return e0
    L=(output,)+inp
    X=[1+F(2,5)*k for k in L]
    Q=[q[61]+k for k in L]
    raw=([e1]*2 if n==1 else [F(sum(L)-2*k,100)-b/2 for k in L] if n==2 else [-F(1,6)]*4)
    t=sum(x*r for x,r in zip(raw,Q))
    S=2*sum(Q[i]*Q[j] for i in range(n+1) for j in range(i))
    f=-n*t/(2*(sum(x*r for x,r in zip(X,Q))+S))
    return -2*X[0]*f*fac(n-1)/prod(Q[1:])
def force(i,L):
    return kernel(K[i],word(K[j] for j in L))
def tail():
    v=F(81)/(q[61]+81)
    a=H**2/(2*v)
    # Gamma integral after translating by a.
    t=sum(a**j*fac(62-j)/(fac(j)*fac(60-j)) for j in range(61))
    return F('.18')*rt(123*(v/H)**2*t/sum(a**j/fac(j) for j in range(300)))

def mixed(rows,test=None):
    gain=[sum(F(K[l]**2,2500)/(q[l]*J[pair[r][l]]) for l in ix if pair[r][l]!=None) for r in ix]
    intercept=Counter()
    lower=Counter()
    white,normal,create=Counter(),Counter(),Counter()
    direct=F()
    for M,o,c in rows:
        # Derivative in each distinct direction, with multiplicity.
        for i,num in Counter(M).items():
            p=neg[i]
            L=list(M)
            L.remove(i)
            n=len(L)
            y=c*num/D[p]
            y2=o*y*y*mult(L)/prod(q[j] for j in L)
            direct+=D[p]*y2
            white[n]+=q[p]*y2
            normal[n]+=y2
            create[n+1]+=(n+1)*gain[p]*y2
            intercept['direct']+=o*y*force(p,L)
            if n==1:
                for z,k in enumerate(pair[p]):
                    if k==None or not K[z]:continue
                    intercept['up']+=o*y*K[z]*force(k,L+[z])/(50*J[k])
            for z,multiplicity in Counter(L).items():
                k=pair[p][neg[z]]
                if k==None or not K[z]:continue
                T=L.copy()
                T.remove(z)
                r=y*multiplicity*K[z]/(50*q[z])
                intercept['down']+=o*r*force(k,T)/J[k]
                marks={(g[k],word(g[t] for t in T)) for g in rot}
                lower[min(marks),len(marks)]+=o*r
    center=sum(intercept.values())/2
    annih=Counter()
    for ((r,T),o),v in lower.items():
        annih[len(T)]+=v*v*mult(T)/(J[r]*prod(q[t] for t in T)*o)
    # CY and Y have opposite Wick parity. Their scalar product integrates to zero.
    CY=[rt(create[n])+rt(annih[n]) for n in range(6)]
    y4=rt(rt(3)*normal[1])+rt(rt(93)*normal[3])
    h=tail()
    amax=max(x/y for x,y in zip(q,J))
    val=(parent.parent/'goal03r16'/'validation.txt').read_text(encoding='utf-8').splitlines()
    def read(name):
        line,=[line for line in val if line.startswith(name+' ') and ' by pairs ' not in line]
        return list(map(F,line[len(name):].split()))
    delta=list(map(F,['0','.002515','.005493','.010620','.010218','.005915']))
    assert all(a<=b for a,b in zip(read('δ(N²)'),delta,strict=True))
    assert sum(r*r for r in read('R'))<F('.006391') and sum(r*r for r in read('N'))<F('.012608')
    A=F('.012608')+amax*F('.006391')/4+2*h*F('.4762')**2
    B=direct+sum(v*v for v in CY)+2*h*y4*y4
    corr=sum(r*(rt(white[n])+rt(amax)*CY[n]) for n,r in enumerate(delta))/2
    radius=rt(A*B)+corr
    if test is None:
        assert F(result['first'][0])<=center-radius and F(result['first'][1])>=center+radius
    else:
        assert F(test['first_upper'])>=center+radius
    return center,radius,dict(center_floor=fmt(center,False),radius=fmt(radius),core=fmt(rt(A*B)),
        delta=fmt(corr),center_halves={k:fmt(y/2) for k,y in intercept.items()})

@lru_cache(None)
def block(M):
    v=word(abs(sum(ball[i][t] for i in M)) for t in range(3))
    return v,len(set(permutations(v)))*2**(3-v.count(0))

@lru_cache(None)
def inv(left,right,j):
    eps=F(result['higher'][str(j)][1])
    l=eps+F(sum(left),len(left))
    r=eps+F(sum(right),len(right))
    if j<0:return 1/(l*r)
    return rt(rt((l*r)**-3)) if j==2 else rt(1/l)/r

def high(rows,test=None):
    # V is the ordered tensor of derivatives divided by j!, normalized by sqrt(m!).
    # Sum every distinct ordering, with the cut always in the same positions.
    bins=Counter()
    for M,o,c in rows:
        n=len(M)
        if not n:continue
        for j in ([-2] if n==2 else [2,3,-4]):
            d=abs(j)
            m=n-d
            l=d//2
            a=o*(c*mult(M)/fac(d))**2/fac(m)
            for v in set(permutations(M)):
                L,R,G=v[:l],v[l:d],v[d:]
                t=a*inv(word(K[i] for i in L),word(K[i] for i in R),j)/prod(q[i] for i in G)
                for side in ([R,()] if m else [R]):
                    for z in range(m+1):
                        p,h=block(side+G[:z])
                        bins[j,bool(side),z,p,h]+=ceil(t*prec/h)
    data=json.loads((parent/'weighted'/'moments.json').read_bytes())['costs']
    field={2:F('.247')**2,4:F(data['field']['4'])}
    grad={2:F('.086788'),4:F(data['gradient']['4'])}
    prices={}
    for j in (-2,-4,2,3):
        ref,eps=(result['higher'] if test is None else test['other'])[str(j)]
        assert eps==result['higher'][str(j)][1]
        rates={n:grad[n]+F(eps)*field[n] for n in (2,4)}
        if j<0:
            val=max(t for (a,*_),t in bins.items() if a==j)
            prices[j]=rates[-j]*rt(F(val,prec))
        else:
            m=4-j
            # Trace with four vertices and four compulsory blocks. Enumerate
            # the three types of opposite edges meeting vertex 1.
            sums=Counter()
            for (a,side,z,p,h),t in bins.items():
                if a==j:sums[side,z]+=h*t*t
            value=0
            for x,y,z in product(range(m+1),repeat=3):
                if x+y+z!=m:continue
                u=fac(m)//(fac(x)*fac(y)*fac(z))
                value+=u*u*min(sums[True,x],sums[True,m-y],sums[False,z])
            factor=rates[4]*(rates[2] if j==2 else rates[4])**2
            prices[j]=rt(rt(factor*F(value,prec*prec)))
        assert prices[j]<=F(ref)
    return sum(prices.values()),{str(j):fmt(v) for j,v in prices.items()}

def main():
    rows,gamma,report=assemble()
    center,radius,report['mixed']=mixed(rows)
    cost,report['higher']=high(rows)
    low,highval=gamma+center-radius-cost,gamma+center+radius+cost
    assert F(result['mu_U_squared_lower'])<=low and highval<=F(result['mu_U_squared_upper'])
    report['interval']=[fmt(low,False),fmt(highval)]
    report['scope']='Independent arithmetic. Same upstream force, displacement, and score inputs as flow.json.'
    return report

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
