"""Price the time interpolation and Legendre integration defects in the A=3 block."""
from pathlib import Path
import sys
path=Path(__file__).resolve().parent
sys.path.insert(0,str(path.parent/'density_bern_three'))
from enclose import *
from math import gamma,sqrt
op=np.asarray(read(local/'middle5.json')['op'])
h=f.h
assert h==.004
def matrix(j):
    # 1,2,3 are full reachable, 4 only the explicit recourse operator.
    G=op[:8].copy()
    if j<4:G[2*j+2:]=0
    else:G[6:]=0;G[4:,6:]=0
    return G
def complete(X,k):
    u=[1.]+[0.]*k
    for x in X:
        for j in range(1,k+1):u[j]+=x*u[j-1]
    return u[k]
def pure(freq,j):
    # Lagrange interpolation defect for x**j exp(-T*x), 0<=x<=1.
    # T is uniform simplex convex combination of freq.
    T=max(freq)
    exponent=1.-j/(19-j)
    d=3
    assert exponent*T<=9.5
    k=18-j-d
    combined=complete(freq,k)/comb(k+j,j)
    c=comb(18,j)*factorial(j)/factorial(18)/comb(36,18)
    return c*T**d*combined/(1.+exponent*T/19)**9
def gauss(freq,j):
    # Gauss error on u**j exp[-(A(1-u)+B*u)].
    T=max(freq)
    return sum(comb(36,r)*factorial(j)/factorial(j-r)*T**(36-r)for r in range(j+1))/(37*comb(36,18)**2*factorial(36))
def direct_error(E):
    k=active(E);q0=f.q(k)
    paths={(1,):1./sqrt(q0)}
    records=[]
    node=np.zeros(8)
    for j in range(5):
        interp=np.zeros(8);quad=np.zeros(8);mass=np.zeros(8);end=np.zeros(8)
        if j:
            M=matrix(j)
            paths={p+(n,):w*M[n,p[-1]]for p,w in paths.items()for n in range(1,8)if M[n,p[-1]]}
        for p,w in paths.items():
            freq=[4*h*q0]+[4*h*(81.+f.m)*m for m in p[1:]]
            norm=w*(4*h)**j/factorial(j)
            mass[p[-1]]+=norm
            interp[p[-1]]+=norm*pure(freq,j)
            if j==4:end[p[-1]]+=norm*gauss(freq+[4*h*sum(f.q(i)for i in E)],4)
            if j:quad[p[-1]]+=norm*j*gauss(freq,j-1)
        if j:node=quad+4*h*M@prev
        prev=interp+18.*node
        records.append({t:u.tolist()for t,u in [('simplex',mass),('quad',quad),('node',node),('interpolation',interp),('uniform',prev),('end_quad',end)]})
    return records
def multiply(x,legs):
    v=np.array(x)
    for g in legs:
        out=np.zeros(len(v)+1)
        out[1:]+=np.sqrt(np.arange(1,len(v)+1)/f.q(g))*v
        out[:-2]+=np.sqrt(np.arange(1,len(v))/f.q(g))*v[1:]
        out[0]=0. # remaining nonempty subset of a,c,d,d cannot sum to zero
        v=out
    return v
def cap(i,s,V,T):
    # Direct Gaussian hypercontractivity and fixed Hölder exponents.
    V=np.array(V)
    assert V[0]==0
    def norm(p):
        def priced(l):
            a=1/p-len(s)/l
            v=sqrt(((1/a-1)**np.arange(len(V)))@(V*V))
            return np.exp(2*40.497*h*T/p)*v*prod(gamma(1+l/2)**(1/l)/sqrt(f.q(b))for b in s)
        return min(priced(l)for l in [16,20,24,32,48,64,96,128])
    c=scalar(i)
    return np.array([norm(2),norm(4),min(norm(1/(.5-1/t))*float(c[str(t)])for t in range(4,25,2))])
def upper(E,records):
    H=op.copy();H[:6,:6]=0;H[:4,6:]=0
    high=H@np.asarray(records[3]['uniform'])
    low=np.asarray(records[4]['uniform'])
    endquad=np.asarray(records[4]['end_quad'])
    late=op@low
    table=defaultdict(lambda:np.zeros((3,3)))
    for early,T,b,w in schedules(E):
        for j,(i,ti)in enumerate(early):
            k=f.root.index(i)
            slots=early[:j]+early[j+1:]
            rest=[a for a,t in slots]
            w0=abs(w)*1e6
            area=(T-b)*(.5*(T-b)+b-ti)
            table['tail'][k]+=w0*area*cap(i,rest,high,T-ti)
            table['latest'][k]+=w0*area*cap(i,rest,late,T-ti)
            table['end'][k]+=w0*(T-ti)/h*cap(i,[],multiply(low,rest),0)
            table['end_integral'][k]+=w0*(T-b)/h*cap(i,[],multiply(endquad,rest),0)
            if b and not ti:
                B=[a for a,t in slots if t==b]
                A=[a for a,t in slots if t==0]
                mid=op@multiply(low[:6],B).tolist() if len(B)==2 else op[:,:7]@multiply(low[:6],B)
                table['middle'][k]+=w0*b*b*.5*cap(i,A,mid,b)
    return table
def run():
    records={}
    terms=defaultdict(lambda:np.zeros((3,3)))
    for E in selected():
        rows=direct_error(E)
        records[code(E)]=rows
        account=upper(E,rows)
        for k,v in account.items():terms[k]+=v
        for j,r in enumerate(rows):print(code(E),j,max(r['uniform']),max(r['interpolation']),max(r['node']))
    V=np.array(read(path.parent/'density_bern_three'/'lowprice.json')['4_g']['joint']['matrix'])
    def fees0(X):return fees(np.column_stack((X,V[:,3])))
    charges={t:fees0(x)for t,x in terms.items()}
    price=fees0(sum(terms.values()))
    V[:,:3]+=sum(terms.values())
    print('terms',{t:v['total']for t,v in charges.items()})
    print('price',price,'joint',fees(V))
    return dict(paths=records,terms=charges,price=price,joint=fees(V))
if __name__=='__main__':
    a=run()
