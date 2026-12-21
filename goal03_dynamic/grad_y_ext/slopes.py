"""Improved unweighted derivative rates, with a positive tail integration."""
from sharp import *
sys.path.insert(0,str(here))
import transfer as prev
from itertools import permutations
src=read('grad_y_ext/sharp.json')
rows=read('grad_y_ext/rows.json')
alpha=prev.alpha
force={k:{p:F(src[str(k)][str(p)]['norm']) for p in (6,8,10,12)} for k in (0,9,18,45)}
force[0][14]=F(baseline['0']['14']['norm'])

def coeff(k,p):return F(rows[str(k)][str(p)]['norm'])
@cache
def heat(k,t,i):
    z=k*t
    # phi_i(z) is the i-th integral of exp(-z) on a unit interval.
    m=sum((-z)**r/fac(i+r) for r in range(13))
    assert 0<m<=F(1,fac(i)) and 0<=z<=F('1.44')
    return round_up(m)

@cache
def price(k,h):
    # L6 of |q_j(s)| / s, uniform for 0 < s <= h.
    ang=up(F(1,4*ns[k]),6)
    raw=force[k][6]
    energy=min(force[0][p]*prev.radial(a) for p in (8,10,12) for a in pows if F(1,p)+F(1,a)<=F(1,6))
    active=min(force[0][p]*prev.gradient(a) for p in (8,10,12) for a in pows if F(1,p)+F(1,a)<=F(1,6))
    row=coeff(k,12)*force[0][12]
    U=ang*force[0][6]
    best=[]
    for i in range(32):
        low=h*i/32; high=h*(i+1)/32
        first=heat(k,low,1)*raw
        opt={'shell':U,'row':first+heat(k,low,2)*high*row,
             'energy':first+up(high*heat(2*k,low,1))*energy/2+F('.04')*up(k)*heat(k,low,2)*high*active}
        best.append(min((v,n) for n,v in opt.items()))
    main=max(t[0] for t in best)
    # Integrate the analytic exponential upper tail from cap to infinity.
    opts=[]
    for p in (8,10,12,14):
        c=F(1)-F(6,p)
        rate=F('.3')*c-6*alpha*h
        assert rate>0
        for cap in range(325,851,5):
            term=(F('.3')*cap-F('95.324'))*c
            norm=prev.E(6*(alpha*cap-1)*h)
            tail=6*alpha*h/rate*(ang*force[0][p])**6*prev.neg_exp(term)
            opts.append((up(norm*(main**6+tail),6),p,cap,tail))
    val,p,cap,tail=min(opts)
    return val,dict(slope=show(val),rescaled=show(main),pieces=Counter(t[1] for t in best),p=p,cap=cap,tail6=show(tail))

def hist(i,j,k,l,h):
    G=prev.advance
    lab=prev.label
    v=prev.dr[lab[i]]
    return 6*price(j,h)[0]*up(G(3,v,h))*up(G(3,prev.legs[str(k)],h),6)*up(G(3,prev.legs[str(l)],h),6)

def run():
    lab=prev.label
    out=[]
    for h in (F(1,1000),F(1,500),F(1,250),F(3,500),F(1,125),F(3,250),F(2,125)):
        slopes={k:price(k,h)[1] for k in ks}
        charges={lab[i]+lab[j]:show(hist(i,j,k,l,h))
                 for i,j,k,l in sorted(set(permutations((9,18,18,45)))) if k<=l}
        out.append(dict(max_lag=str(h),J_slope=slopes,history_slope=charges))
    return out
if __name__=='__main__':print(json.dumps(run(),indent=1))
