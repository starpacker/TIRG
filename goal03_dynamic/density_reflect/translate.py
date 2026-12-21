"""One true-OU Duhamel difference, nonzero momentum, using the source in H^-1."""
from schur import *
from math import exp,expm1,sqrt
def support_shift(m,k,kinetic=None):
    return [(j,t)for j in range(1,m+2)for t in range(j,9*j+1)
            if (t-sq(k))%2==0 and (kinetic is None or t in kinetic)]
def gradient_trial(m,k,kinetic):
    ans={}
    for j,K in support_shift(m,k,kinetic):
        r=(m+1-j)*q0/rate(m+1,K)
        for z,u in enumerate([r,1-r]):ans[j,K,z]=max(1,isqrt(u*10**10//1))
    return ans
def prices(m,k,plans):
    assert sq(k) and m>=1
    tables={x:Counter()for x in plans}
    for n in range(max(1,m-3),m+4):
        data=box(m,n,k)
        for tag,sel in plans.items():
            V=gradient_trial(m,k,sel)
            a=charges(m,data,V,True)
            tables[tag].update(a)
    return tables
def ratio(t,L,cost):
    vals={}
    for tag,b,eta in [('old',40.497,.68261479),('new',43.27802432937124,.632310375)]:
        v=exp(b*t)*cost*sqrt(-expm1(-2*(L+b)*t)*L/(4*(1-eta)*(L+b)))
        vals[tag]=v
    return min(vals.values())
def study_shift():
    out={}
    for k in [(1,0,0),(1,1,0),(1,2,0)]:
        pts={}
        for m in range(3,7):
            def nearest(a):
                u=sq(k)%2
                return 2*round((m+1)*(a-2.974)/18-u/2)+u
            sel={a:{nearest(a)}for a in (30,40,50)}
            tab=prices(m,k,sel)
            info={}
            for a,values in tab.items():
                L=rate(m+1,nearest(a))
                cost=ceil6(root(max(values.values())))
                info[a]=dict(K=nearest(a),Lambda=float(L),by_j={j:ceil6(root(values[j,w]))for j,w in values},bound=cost,
                             relative_at_004=ratio(.004,float(L),float(cost)),relative_at_016=ratio(.016,float(L),float(cost)))
            print(sq(k),m+1,[round(x['relative_at_004'],4)for x in info.values()],flush=True)
            pts[m+1]=info
        out[sq(k)]=pts
    return out
if __name__=='__main__':
    info=study_shift()
    path=here/'translated.json'
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as w:json.dump(info,w,indent=1);w.write('\n')
    else:
        old=json.loads(path.read_bytes())
        for k,row in info.items():
            for m,r in row.items():
                for a,x in r.items():
                    saved=old[str(k)][str(m)][str(a)]
                    assert x['bound']==saved['bound']
                    assert abs(x['relative_at_004']-saved['relative_at_004'])<1e-10
