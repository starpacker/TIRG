"""Physical Fourier rows. Real directional Gaussian norm for the full linear correction."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'grad_y'))
from field import *
from collections import defaultdict
extended=read('grad_y_ext/extend.json')
baseline=read('grad_y/field.json')
mixed={p:{0:S0[p]**p,1:F((full.get(str(p)) or rad[str(p)])['0']['upper'])/9} for p in pows}
grad={p:{0:9*mixed[p][1]} for p in pows}

for p in range(4,25,2):
    for j in range(2,p//2+1):
        if p<=14:
            x=perp[str(p)]['steps'][str(j)]
            z=cost[str(p)][str(j-1)]
        else:
            row=extended[str(p)]['steps'][str(j)]
            x,z=row['moment'],row['gradient']
        mixed[p][j]=F(x['value'])
        grad[p][j-1]=F(z['bound'])
    W[p]=min(W[p],up(mixed[p][p//2],p))
    B[p]=min(B[p],grad[p][p//2-1])
    sqrtT[p]=up(B[p]*81**(p//2-1),p)
single.cache_clear()
reps={k:next(i for i in N if K(i)==k) for k in ks}
alpha={k:F(k,25)-b for k in ks}

@cache
def gaussian_row(k,t):
    # Real part of a_j u_j - (GW)_j, Cauchy with D_0=t², D_perp=1.
    # Noncentral Gaussian quadratic form, cumulants via very sparse traces.
    j=reps[k]
    col=defaultdict(list)
    for i in S:
        for j1 in (j,neg(j)):
            r=add(i,j1)
            if r in grid:col[i].append((r,F(1,2*t) if r==o else F(1,2)))
    C=defaultdict(Counter)
    for i,h in col.items():
        for r,v in h:
            for s,w in h:C[r][s]+=v*w/q(i)
    for r,line in C.items():
        for s,a in line.items():assert C[s][r]==a
    J=(j,neg(j))
    U={r:{r:F(1)} for r in S}
    cumul=[F()]
    mom=[F(1)]
    prices={}
    for n in range(1,25):
        mean=alpha[k]**2/4*sum(U[r].get(s,0) for r in J for s in J)
        P={r:Counter() for r in S}
        for r in S:
            for l,a in U[r].items():
                for v,z in C[l].items():
                    P[r][v]+=a*z
        tr=sum(P[r][r] for r in S)
        cumul.append(round_up(2**(n-1)*fac(n-1)*(tr+n*mean)))
        mom.append(round_up(sum(comb(n-1,r-1)*cumul[r]*mom[n-r] for r in range(1,n+1))))
        prices[2*n]=up(mom[n]*4**n/comb(2*n,n),2*n)
        U=P
    return prices

@cache
def disp(p,t):
    l=t*t
    return up(sum(comb(p//2,j)*l**(p//2-j)*(1-l)**j*min(mixed[p][j],grad[p][j-1]/9 if j else mixed[p][j]) for j in range(p//2+1)),p)

def dir_cost(k,p):
    a=[]
    for t in map(F,['.125','.2','.3','.4','.5','.65','1']):
        z=gaussian_row(k,t)
        for r in range(p+2,25,2):
            h=exponent(p,r)
            if h>48:continue
            a.append((z[h]*disp(r,t),str(t),h,r))
    return min(a)

def mixed_du(k,p):
    # Displacements d*u. Use z=w²/s² to price d^p w^p.
    vals=[]
    for j in range(p//2+1):
        a,b=p//2-j,p//2
        z=F(a,a+b)
        D=z**a*(1-z)**b
        if not k:
            vals.append(mixed[2*p][j]*D)
            if j:vals.append(grad[2*p][j-1]*D/9)
        elif j:
            vals.append(2*grad[2*p][j-1]*D/(k*ns[k]*2**(p//2)))
    return up(min(vals),p)


@cache
def convolution():
    price=F();variance=F()
    for k in N:
        a=b_=F()
        for i,j in pairs[k]:
            if o in (i,j):continue
            a+=F(1,1+(add(i,neg(j)) not in N))
            b_+=1/q(i)
        price=max(price,a);variance=max(variance,b_)
    return up(price),up(variance)

def mul_real(p):
    return convolution()[1]*up(122*prod(range(1,p,2)),p)

def quad(k,p):
    if not k:coeff=convolution()[0]
    else:
        # Numerical radius of the truncated shift S_j.
        j=reps[k]
        def length(i):
            n=1
            while add(i,j) in N:i=add(i,j);n+=1
            return n
        n=max(map(length,N))
        # lambda_max of the tridiagonal path with off-diagonals 1/2.
        def check(z):
            u,v=F(1),z
            for _ in range(2,n+1):
                u,v=v,z*v-u/4
                if v<=0:return False
            return True
        coeff=next(F(m,1000) for m in range(1,1001) if check(F(m,1000)))
    return coeff*W[2*p]**2/2

def run():
    z={}
    for k in (0,9,18,45):
        z[k]={}
        for p in (6,8,10,12):
            old=baseline[str(k)][str(p)]
            a=list(map(F,old['terms']))
            if k:
                v,t,h,r=dir_cost(k,p)
                linear=min(v,sum(a[1:4])+a[5])
                info=dict(t=t,h=h,r=r,price=show(v))
            else:
                linear=a[1]+cov(p,lambda r:W[r],normal)+a[3]+cov(p,lambda r:W[r],mul_real)
                info={}
            du=min(a[4],mixed_du(k,p))
            sq=min(a[6],quad(k,p))
            total=min(F(old['norm']),a[0]+linear+du+sq)
            z[k][p]=dict(norm=show(total),base=show(a[0]),linear=show(linear),du=show(du),quad=show(sq),choice=info)
    return z

if __name__=='__main__':print(json.dumps(run(),indent=1))
