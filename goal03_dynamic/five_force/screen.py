"""Pilot at fixed displacement orders, priced before resolving the individual split pairs."""
import sys
from pathlib import Path
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'five_zero'))
from reverse import *
import physical as ph
from physical import a,rounded,power,prod,block,bound
assert __debug__

def basis_table(signed=False):
    by_d=defaultdict(lambda:defaultdict(Counter))
    for t,w in weights().items():
        for j in range(-1,max(t)):
            for i,k in enumerate(legs):
                if t[i]<=j:continue
                other=tuple((legs[b],t[b] if t[b]<=j else -1) for b in slots if b!=i)
                label=canonical(other+((k,-3),))
                for e in {z for p,r,z in pairs(k)}:
                    add(by_d[e][j,label],cut(t,j,i,e,w),2)
    drift=defaultdict(dict)
    static=defaultdict(dict)
    for d,data in by_d.items():
        for tag,row in parts(data).items():drift[tag][d]=row
        at=defaultdict(Counter)
        pre={}
        for (j,label),row in data.items():
            tag=canonical(tuple((k,-3 if t==-3 else -1) for k,t in label))
            if j<0:
                assert tag not in pre
                pre[tag]=preparation(row)
            else:
                t,b=fee(label,j)[1]
                add(at[tag],row,1,t,b)
        for tag in at:
            L,U=addall([pre[tag],price(at[tag])[:2]])
            static[tag][d]=(L,U) if signed else max(abs(L),abs(U))
    return static,drift

def coeff(row):
    v=[0]*(N+1)
    e=0
    for (t,b,k),f in row.items():
        m=down(f)*exp0(t)
        for j,x in enumerate(basis(b,k)):v[j]+=m*x
        e+=abs(f.numerator)//f.denominator+2
    return [abs(F(x,den))+e*err for x in v]

def split(label):
    k,=[b for b,t in label if t==-3]
    touched={p for b,t in label if t!=-3 for p in (b,neg(b))}
    special=[];free=[]
    for p,r,d in pairs(k):
        (special if p in touched or r in touched else free).append((p,r,d))
    return tuple(free),special

@cache
def GG(free):
    # Row sum bound on the spectral radius of the symmetric real-part quadratic.
    val=F()
    row=Counter()
    for p,r,d in free:
        u=F(10**6,q(p)*q(r))
        val+=u
        for k in (p,r,neg(p),neg(r)):row[k]+=power(u,F(1,2))/4
    R=max(row.values())
    tr4=R**2*val/4
    tr6=R**2*tr4
    return [F(1),val,2*val**2+128*tr4,6*val**3+1152*val*tr4+12288*tr6]

@cache
def GW(free):
    # Sum of squared independent Gaussian moduli with multiplicities.
    vals=Counter(min(z,neg(z)) for p,r,d in free for z in (p,r))
    t=[F(1)]+[F()]*6
    for k,n in vals.items():
        for j in range(1,7):t[j]+=t[j-1]*F(1000*n,q(k))
    return [x*factorial(j) for j,x in enumerate(t)]

def log_interp(tab,u):
    i,r=divmod(u/2,1)
    if not r:return tab[i]
    return power(tab[i],1-r)*power(tab[i+1],r)

@cache
def position(r,free,terms,signed):
    # terms includes the five Y factors and every simultaneous unmarked leg.
    n=2+sum(c for k,c in terms)
    assert n<=r
    sums=[F()]*3
    for choices in product(*(range(c+1) for k,c in terms)):
        d=sum(choices)
        c=prod(comb(m,f) for (_,m),f in zip(terms,choices))
        z=sum(f for (k,m),f in zip(terms,choices) if k==zero)
        W=tuple(sorted((k,f) for (k,m),f in zip(terms,choices) if f and k!=zero))
        for j in range(3):
            if signed and d+j==0:continue
            degree=d+j
            if j==0:
                disp=ph.displacement(r,z,W) if d else F(1)
            else:
                M=degree-z
                angle=power(F(j,M),F(j,2))*prod(power(F(f,2*M),F(f,2)) for k,f in W)
                disp=angle*a.displacement(z,M,r,0)/(2 if j==2 else 1)
            if n>degree:
                u=F(r,n-degree)
                g=prod(ph.G(k,u*(m-f)) for (k,m),f in zip(terms,choices) if f<m)
                if j==0:g*=log_interp(GG(free),u)
                if j==1:g*=log_interp(GW(free),u)
                disp*=power(g,1/u)
            sums[j]+=rounded(c*disp)
    return sums

def basic(label,force,static):
    r=10 if static else 12
    free,special=split(label)
    times=defaultdict(list)
    base=F(1)
    for b,t in label:
        if t==-3:continue
        if t==-2:base*=force[q(b)]
        else:times[t].append(b)
    times[-1]+=[zero]*5
    for t,v in times.items():
        if t!=-1:base*=bound(r,block(v))
    cost=position(r,free,block(times[-1]),static)
    other=[]
    for p,v,d in special:
        z=opposites(tuple((k,t) for k,t in label if t!=-3)+((p,-1),(v,-1)))
        other.append((d,z,base*bound(r,block(times[-1]+[p,v]))))
    return [base*x for x in cost],other,{z for p,v,z in free}

def sumup(rows,force,static):
    total=Counter()
    total_by_mode=defaultdict(Counter)
    size=Counter()
    for tag,coeffs in rows.items():
        label=tag if static else tag[-1]
        k,=[b for b,t in label if t==-3]
        key=str((q(k)-2974)//1000)
        price0,extra,keep=basic(label,force,static)
        size[len(split(label)[0])]+=1
        data={d:[v] if static else coeff(v) for d,v in coeffs.items()}
        width=1 if static else N+1
        common=sum(max(data[d][j] for d in keep) for j in range(width))/width
        for group in (total,total_by_mode[key]):
            for t,v in zip(('GG','GW','WW'),price0):
                group[t]+=rounded(common*v)
            for d,z,v in extra:
                group['special_'+str(z)]+=rounded(v*sum(data[d])/width)
    def fmtall(x):
        return dict(upper=fmt(sum(x.values()),True),terms={k:fmt(v,True) for k,v in x.items()})
    return dict(count=len(rows),free_counts=dict(size),by_split={k:fmtall(v) for k,v in total_by_mode.items()},
                total=fmtall(total))
def run():
    stat,lag=basis_table()
    force=ph.force()
    return dict(static=sumup(stat,force,True),drift=sumup(lag,force,False),new_draws=0)
if __name__=='__main__':print(json.dumps(run(),indent=1))
