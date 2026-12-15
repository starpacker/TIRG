"""A tail-adaptive dual bound on the camera KL tangent gap. Both drive signs."""
from pathlib import Path
import sys, json, math
import numpy as np
from mpmath import iv
from scipy.special import ndtr,ndtri
base=Path(__file__).resolve().parent
repo=base.parents[1]
sys.path.insert(0,str(base.parent/'label'))
sys.path.insert(0,str(repo/'goal03r2'))
import pay, marginal
iv.dps=86
R=iv.mpf
exp=iv.exp;ln=iv.log;sqrt=iv.sqrt
def outward(x):return math.nextafter(float(x.b),math.inf)
def hierarchy():
    # Compare P and Q separately to the common passive measure.
    # Candidate optimization in binary64, then enclose the selected node exactly.
    radii={i:p.b for i,p in marginal.probs.items() if i>=10}
    h=np.array(list(radii))
    l=h/10
    v=np.sqrt(2*l)
    risk=np.array([outward(radii[i]) for i in h])
    z=-ndtri(risk)
    cap,tail=marginal.logtail()
    assert tail<R('1.9e-17') and cap==R('161.5')
    profile=[]
    for i in list(range(40,201))+list(range(202,324,2))+[323]:
        s=i/2.
        a=np.arange(int(2*s),int(7*s)+1)/8
        # At log threshold a, P/R and R/Q hinge caps need not coincide.
        x=a[:,None]/v
        y=(s-a[:,None])/v
        f=ndtr(v/2-x)-np.exp(a[:,None])*ndtr(-v/2-x)+ndtr(v-z)
        g=np.exp(a[:,None])*(ndtr(v/2-y)-np.exp(s-a[:,None])*ndtr(-v/2-y)+risk)
        u=(f.min(1)+g.min(1)).argmin()
        idx,jdx=f[u].argmin(),g[u].argmin()
        r,b=int(h[idx]),int(h[jdx])
        p=R(i)/2;t=R(int(round(a[u]*8)))/8
        q=R(int(np.floor(z[idx]*1e5-1)))/10**5
        assert q>0 and pay.tail(q)>radii[r]
        def core(l,x):
            m=sqrt(l/5)
            return pay.tail(x/m-m/2)-exp(x)*pay.tail(x/m+m/2)
        c1=core(R(r),t)+pay.tail(q-sqrt(R(r)/5))
        c2=exp(t)*(core(R(b),p-t)+radii[b])
        assert c1>0 and c2>0
        profile.append((p,c1+c2))
    return profile,tail
def points():
    ref=json.load(open(base.parent/'tilt/price.json'))
    def exact(z):
        a,b=z.as_integer_ratio()
        return R(a)/b
    values={v['i']:exact(v['H']) for v in ref['grid']}
    extra,last=hierarchy()
    for t,p in extra:
        idx=int(round(100*float(t.mid)))
        values[idx]=min(values.get(idx,R(1)),p)
    lines=[];level=R(1)
    for i in sorted(values):
        level=min(level,values[i])
        lines.append((R(i)/100,level))
    assert lines[-1][0]==R('161.5')
    return lines,last
def stream(lines,last):
    # Integrate 1+exp(-s) and 8 exp(s)/(1+exp(s))^3 against the same call curve.
    def prim(s):
        z=exp(s)
        return [(s-1/z,z+s),(-4/(1+z)**2,-8/(1+z)+4/(1+z)**2)]
    x,h=lines[-1]
    px=prim(x)
    cost=[2*last,R(0)]
    out=[]
    for y,f in lines[-2::-1]:
        py=prim(y)
        for j,((a,b),(c,d)) in enumerate(zip(px,py)):
            cost[j]+=f*(a-c)+(h-f)*((b-d)-exp(y)*(a-c))/(exp(x)-exp(y))
        x,h,px=y,f,py
        out.append((x,h,*cost))
    return out[::-1]
def pair(q):
    s=ln((1+q)/(1-q))
    return q*s,s+2*q/(1-q*q)
def quotes(data,q):
    q=R(q)
    f,g=pair(q)
    out=[]
    for s,h,A,B in data:
        # Work in a=1-x directly near 1. Never recover a by cancellation.
        a=2/(1+exp(s))
        x=1-a
        K=x*s
        diff=x-q
        assert diff>0
        C=(K-f-g*diff)/diff**2
        kink=a*(s-g-2*C*diff)+2*x/(2-a)
        assert kink>0 and C>2/(1-q*q)**2 and 2/(a*(2-a))**2>C
        b=kink*h+A-C*B
        assert b>0
        out.append((float(s.mid),outward(C),outward(b)))
    return out
def price(data,q,eps):
    lines=quotes(data,q)
    def option(r):
        t,c,b=min(lines,key=lambda row:row[1]*r+row[2])
        val=R(str(r))*R(c)+R(b)
        return t,c,b,outward(val)
    return [option(e) for e in eps]
def run():
    x,last=points()
    for s,h in x:
        if float(s.mid) in (4.,8.,12.,20.,30.,40.,60.,80.,100.,161.5):
            print('hinge',float(s),outward(h))
    print('cap excess',outward(last))
    data=stream(x,last)
    e=[.023,.004,1e-5,1e-8,1e-10,1e-12,1e-14,1e-16,0.]
    for q in ('0','.02','.25'):
        print('trial radius',q)
        for v,r in zip(e,price(data,q,e)):print(v,*r)
if __name__=='__main__':run()
