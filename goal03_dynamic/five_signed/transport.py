"""Signed variation of the reverse marked history. No new draws."""
import sys
from pathlib import Path
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'five_force'))
import grouped as g
from grouped import (F,Counter,defaultdict,cache,comb,factorial,json,h,D,q,Q,legs,
                     basis_table,canonical,neg,addall,fmt,interval,pairs)
assert __debug__ and D==250000 and h==F(1,250)

def modes(label):
    split,=[k for k,t in label if t==-3]
    marked,=[k for k,t in label if t==-2]
    return q(split),q(marked)
def terminal(k,delta):return k+4*2974+delta
def R(label):return sum(q(k) for k,t in label if t in (-2,0))
def rate(label,delta):
    return terminal(modes(label)[0],delta)+sum(q(k) for k,t in label if t==-1)
def cap(label,l):
    return canonical(tuple((k,(-1 if t>l else t)) for k,t in label))
def unweight(row,r):
    # Divide a Laurent polynomial by 1-exp(-r/D), exactly. The parent
    # normalization has already included D/r.
    by=defaultdict(Counter)
    for (t,b,o),v in row.items():
        assert not o
        by[b][t]+=v
    out=Counter()
    for b,x in by.items():
        bottom=min(x)
        while x:
            t=max(x)
            v=x.pop(t)
            if not v:continue
            assert t-r>=bottom
            x[t-r]+=v
            out[t,b,0]+=v
    return out

def take(row,nu,t0,b0,partial):
    # e^((t0+b0*w)/D) * integral_(partial?w:0)^1 e^(-nu*u/D) row(u) du
    out=Counter()
    for (t,b,j),v in row.items():
        a=b-nu
        c=t+t0
        if not a:
            out[c,b0,0]+=v/(j+1)
            if partial:out[c,b0,j+1]-=v/(j+1)
            continue
        y=F(D,a)
        if j==0:
            out[c+a,b0,0]+=v*y
            out[c,b0+(a if partial else 0),0]-=v*y
        else:
            assert j==1
            out[c+a,b0,0]+=v*y*(1-y)
            out[c,b0+(a if partial else 0),0]+=v*y*y
            if partial:out[c,b0+a,1]-=v*y
    return out

def merge(out,source,m=1,t=0,b=0):
    for (a,j,o),v in source.items():out[a+t,b+j,o]+=v*m

def transfer(lag):
    # Store kernel in d(t/h), including h from the last generator.
    data=defaultdict(lambda:defaultdict(Counter))
    for (kind,k,label),channels in lag.items():
        r=R(label)
        mid=[(q(a),b) for a,b in label if b>0]
        for d,row in channels.items():
            nu=rate(label,d)
            if not mid:
                assert kind=='lag'
                for p in range(k+1):
                    x=take(row,nu,-nu*(k-p),nu,p==k)
                    merge(data['lag',p,label][d],x,h)
                continue
            assert kind=='middle'
            ell=min(b for a,b in mid)
            assert 0<ell<=k
            # Stopped middle markers retain their integer position relative
            # to l. The v integral is a common normalized positive average.
            for p in range(ell,k+1):
                v0=nu+sum(a for a,b in mid if b>p)
                t0=-nu*(k-p)-sum(a*(b-p) for a,b in mid if b>p)
                x=take(row,nu,t0,v0,p==k)
                merge(data['middle',p,cap(label,p)][d],x,h)
            # Before the first middle stop, integrate the exact v weight at
            # fixed lag p+w. The restriction is v<=ell-p-w.
            bare=unweight(row,r)
            v0=nu+sum(a for a,b in mid)
            assert v0!=r
            for p in range(ell):
                t0=-nu*(k-p)-sum(a*(b-p) for a,b in mid)
                x=take(bare,nu,t0,v0,False)
                dst=data['lag',p,cap(label,0)][d]
                mul=h*F(r,r-v0)
                merge(dst,x,mul)
                merge(dst,x,-mul,v0-r,(r-v0) if p==ell-1 else 0)
    return {tag:{d:{z:v for z,v in row.items() if v} for d,row in channels.items()}
            for tag,channels in data.items()}

def collect(lag):
    data=transfer(lag)
    s=defaultdict(lambda:defaultdict(Counter))
    for (kind,p,label),channels in data.items():
        if kind!='lag' or p:continue
        for d,row in channels.items():
            mark=s[modes(label)][d]
            for (t,b,j),v in row.items():
                if j==0:mark[t]+=v/h
    return s,data

def integral(row):
    out=Counter()
    for (t,b,j),v in take(row,0,0,0,False).items():
        assert not b and not j
        out[t]+=v
    return out
def enclose(x):
    c=e=F()
    for t,v in x.items():
        c+=g.exp0(t)*v
        e+=2*abs(v)
    return (c-e)/g.scale,(c+e)/g.scale
def conservation(lag,s,data):
    # Exact symbolic comparison of exp(t/D) coefficients for every split,
    # marked shell and detuning. Q is in physical units.
    z=defaultdict(Counter)
    for index,rows in s.items():
        for d,row in rows.items():z[index,d].update(row)
    for old,sgn in ((lag,-1),(data,1)):
        for (kind,p,label),channels in old.items():
            for d,row in channels.items():
                v=F(rate(label,d),1000) if sgn==1 else F(-1)
                for t,c in integral(row).items():z[modes(label),d][t]+=c*v
    for k,y in z.items():assert not any(y.values()),(k,enclose(y))
    return len(z)
def measure(data):
    costs=Counter()
    summed={}
    for tag,rows in data.items():
        co=list(map(g.coeff,rows.values()))
        assert all(len(v)==g.N+1 for v in co)
        u=sum(map(max,zip(*co)))/(g.N+1)
        costs[modes(tag[2])]+=u
        summed[tag]=u
    return costs,summed
def absmax(interval):return max(map(abs,interval))
def fmt1(x):return fmt(x,True)
def prices(a,s,data,old):
    result={}
    before,_=measure(old)
    after,each=measure(data)
    for label,channels in a.items():
        k,=[q(x) for x,t in label if t==-3]
        tab={}
        merged={}
        for d,cc in channels.items():
            eq=[cc]
            entries={}
            for (sp,m),row in s.items():
                if sp!=k:continue
                y=enclose(row[d])
                entries[m]=interval(y)
                eq.append(tuple(F(m,500)*x for x in y))
            x=addall(eq)
            merged[d]=x
            tab[d]=dict(C=interval(cc),S=entries,common=interval(x))
        result[k]=dict(base_common=fmt1(max(map(absmax,channels.values()))),
                       after_ibp=fmt1(max(map(absmax,merged.values()))),
                       S={m:fmt1(max(absmax(enclose(y)) for y in row.values()))
                            for (sp,m),row in s.items() if k==sp},
                       before={m:fmt1(v) for (sp,m),v in before.items() if k==sp},
                       residual={m:fmt1(v) for (sp,m),v in after.items() if k==sp},
                       channels=tab)
    total=sum(before.values())
    S=sum(max(absmax(enclose(y)) for y in row.values()) for row in s.values())
    rem=sum(after.values())
    return dict(by_split=result,initial=fmt1(total),projected=fmt1(S),residual=fmt1(rem),
                ratio=fmt1(rem/total))
def run():
    a,b=basis_table(True)
    s,t=collect(b)
    n=conservation(b,s,t)
    return dict(identity_count=n,variants=len(t),**prices(a,s,t,b))
if __name__=='__main__':print(json.dumps(run(),indent=1))
