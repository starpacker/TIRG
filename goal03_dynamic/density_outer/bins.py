"""Uniform rank and kinetic bounds with the affine normalization reserved."""
from combine import *
def compute():
    s=system()
    cred=F(s['constant'])
    E=F(s['energy']);sigma=F(s['sigma'])
    byk={F(k)/100:F(v)-cred for k,v in s['budgets'].items()}
    @cache
    def cap(x):
        assert x>R
        return min(E,min(c/(1+k-F(R)/x) for k,c in byk.items()))
    t,w,k,u,B=metric()
    tab={K[i]//9:N[i] for i in range(len(K)) if K[i]}
    out={}
    states={():F()}
    for l in range(11):
        if l:
            states={tuple(sorted(h+(j,))):x+y for h,x in states.items() for j,y in tab.items()}
        if l==1:continue
        for n in (9,10):
            if n<l:continue
            best=Counter();M=Counter()
            for h1,m in states.items():
                r=sum(h1)
                if r%2:continue
                v=F(1487*n,500)+9*r
                miss=(v-9*sum(h1[-3:])-2*F('2.974')>=R)
                cost=w*m+(t*(v-R)if miss else 0)
                for key in ['all','separated'if miss else ('low'if v<R else 'possibly_touched')]:
                    M[key]=max(M[key],v)
                    best[key]=max(best[key],B*v/cost if cost else E)
                    if key=='separated':M['minMiss']=min(v,M.get('minMiss',v))
            out[f'{n},{n-l}']={key:up(min(E,sigma**2*M[key],b,cap(M['minMiss']) if key=='separated'else E))for key,b in best.items()}
    return dict(bins=out,miss_energy={str(k):up(cap(k)) for k in (150,160,180,200,220,240,260,280,300,320,350,400,500,600,700,800)})
if __name__=='__main__':
    ans=compute()
    print(json.dumps(ans,indent=1))
    if '--write'in sys.argv:
        with (here/'bins.json').open('x',encoding='ascii')as f:json.dump(ans,f,indent=1);f.write('\n')
    else:assert ans==read('density_outer/bins')
