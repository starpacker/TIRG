"""Post-opening stress test at the frozen optimum. No new blind claims."""
import json, math
import numpy as np
from scipy.special import betaln,gammaln,logsumexp
from sources import get_ring,save
from test3 import mask,logmix

def alpha(x):
    a=1+math.sqrt(2)
    return min((15+2*x)/(15+6*x),(1+1/(1+4*a))*(1+a*a*x)*math.exp(-x))

def stress(b,k,s,r,cut):
    b=b[r:len(b)-r]
    d=k+s
    x,y,z,u=b[:-k-d],b[k:-d],b[d:-k],b[d+k:]
    nl=int((x&y).sum()+(z&u).sum())
    nh=int((~x&y).sum()+(z&~u).sum())
    a=int((x&y&z&u).sum())
    c=int((y&z&(x^u)).sum())
    v=int((y&z&~x&~u).sum())
    assert nl>=2*a+c and nh>=2*v+c
    m,j=divmod(c,d)
    i=np.arange(m+2,dtype=float)
    base=gammaln(m+1)-gammaln(i[:-1]+1)-gammaln(m+1-i[:-1])-math.log(4)
    def val(beta):
        h=betaln((1+i)/2,1+(a+.5*nl*beta)/d)+betaln((1+i)/2,1+(v+.5*nh*beta)/d)
        if j:q=np.logaddexp(h[:-1],math.log(math.expm1(math.log(2)*j/d))+h[1:])
        else:q=h[:-1]
        return float(logsumexp(base+q))
    raw=val(0.)
    assert abs(raw-logmix((a,c,v),d))<1e-6
    assert val(1)<cut
    gap=(s-2*r-1)*1000/150
    lo,hi=0.,1.
    if raw>cut:
        for _ in range(48):
            mid=(lo+hi)/2
            if val(mid)>cut:lo=mid
            else:hi=mid
    tau=0.
    if lo>0:
        p,q=0.,1024.
        for _ in range(60):
            mid=(p+q)/2
            if alpha(mid)>lo:p=mid
            else:q=mid
        tau=gap/(2*q)
    return dict(s=s,r=r,k=k,n0=nl,n1=nh,counts=[a,c,v],raw=raw,beta=lo,gap_ms=gap,lower_ms=tau)

if __name__=='__main__':
    v=json.load(open('ring.json'))
    path,h=get_ring()
    assert h==v['sha256']
    i=max(range(16),key=lambda j:v['rows'][j]['best']['score'])
    k=v['rows'][i]['best']['k']
    b=mask(np.loadtxt(path,skiprows=1)[:,:-1]/(2*np.pi)+i/16)
    cut=math.log(16*400*40*3/.01)+1e-6
    rows=[stress(b,k,s,r,cut) for r in range(3) for s in range(2*r+1,41)]
    assert abs(rows[0]['raw']-v['score'])<1e-6
    for r in range(3):
        print(max((u for u in rows if u['r']==r),key=lambda w:w['lower_ms']))
    save('ring_gap.json',dict(cut=cut,rows=rows))
