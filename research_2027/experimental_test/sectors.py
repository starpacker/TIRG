"""Exploratory one-bit optical design, original group verdict is immutable."""
from pathlib import Path
import math,csv,io,json,sys
import numpy as np
import frozen as f

def bits(dx,dy):
    t=(np.arctan2(dy,dx)/(2*np.pi))%1
    return ((t<.10)|((t>=.14)&(t<.24))|((t>=.28)&(t<.38))|((t>=.42)&(t<.52)))

def orientation(data):
    reader=csv.DictReader(io.StringIO(data.decode('utf-8-sig')))
    xy=np.array([[float(r[a]) for a in ['posterior_x','posterior_y','base_x','base_y']] for r in reader])
    assert np.isfinite(xy).all()
    x,y=(xy[:,:2]-xy[:,2:]).T
    assert ((x!=0)|(y!=0)).all()
    return bits(x,y)

def pair(b,k,p):
    x,y=b[:-k],b[k:]
    m=np.count_nonzero(x!=y)/(2*len(x))
    tv=max(abs(x.mean()-p),abs(y.mean()-p))
    # Half the L1 error with symmetric off-diagonals and pooled marginal p
    return 1-m/(p*(1-p)),tv

def evidence(b,k,g):
    a,c,d,z=b[:-2*k-g],b[k:-k-g],b[k+g:-k],b[2*k+g:]
    active=c&d
    n0=int(np.count_nonzero(active&a&z))
    n1=int(np.count_nonzero(active&(a!=z)))
    n2=int(active.sum())-n0-n1
    ell=(n0*math.log(.6)+n1*math.log(1.6)+n2*math.log(.1))/(k+g)
    return ell,(n0,n1,n2)

def evaluate(b,k):
    p=float(b.mean())
    if p==0 or p==1:return None
    r,t=pair(b,k,p)
    s,u=pair(b,2*k,p)
    tlog,tc=evidence(b,k,0)
    blog,bc=evidence(b,k,1)
    if not (0<r<1 and r*r<=s<r):return None
    x=(r-s)/(1-r)
    y=(s-r*r)/(1-2*r+s)
    assert abs(y+(1-y)*x-r)<1e-10 and abs(y+(1-y)*x*x-s)<1e-10
    return dict(k=int(k),p=p,r1=r,r2=s,a=x,b=y,tv=max(t,u),
                T=tlog,B=blog,L=min(tlog,blog),T_counts=tc,B_counts=bc)

def track(b,ks,cut):
    arr=[z for k in ks if (z:=evaluate(b,k)) is not None]
    best=max(arr,key=lambda z:z['L'],default=None)
    return dict(n=len(b),eligible=len(arr),best=best,passing=[z['k'] for z in arr if z['L']>=cut])

def run(data,out):
    out=Path(out)
    results={}
    cut=math.log(102*100*2/.01)
    for group in f.GROUPS:
        recs=json.loads((out/(group+'_grid.json')).read_text())
        z,h=f.archive(data,group)
        with z:
            rows=[track(orientation(z.read(r['file'])),f.KS,cut) for r in recs]
        passing=[r['best'] for r in rows if r['passing']]
        print(group,len(passing),len(rows),'best',max(passing,key=lambda z:z['L'],default=None))
        print('max TV',max((z['tv'] for z in passing),default=None))
        results[group]=rows
    f.save(dict(cut=cut,results=results),out/'sectors.json')

if __name__=='__main__':
    run(*(sys.argv[1:] or ['data','out']))
