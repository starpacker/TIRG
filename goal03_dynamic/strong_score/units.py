"""Transfer all prices to the same 344 double-history and 12 endpoint cells."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'burn_stein'))
import burn_prices as b
b.install()
l=b.lag
load=l.load
out=l.out
def run():
    s=load('strong_score/source')
    f=load('strong_score/force')
    M=load('burn_stein/burn_prices')['moments']
    t=load('six_defect/weighted')['mode']
    D={}
    for k,i in zip(b.mm.K,'adc'):
        j=str(k)
        d=[]
        for p,raw in enumerate(s['Dminus2'][i]):
            if not p:vel=F(t[j][0]['upper'])
            else:
                v=s['values'][j+'_'+str(p)]
                vel=min(F(v['velocity2']),F(v['old_vel']))
            d.append(out(min(F(raw),(F(f['rms'][j][p])+2*l.rt(vel))**2)))
        D[i]=d
    l.one,l.two,l.high=f['one'],f['two'],f['high']
    # Only the forward p=2 branch of lag.values asks for these data.
    l.load=lambda key:({k:{'D':v} for k,v in f['rms'].items()} if key=='force_review/rms' else load(key))
    pairs=b.pairs(D,M)
    l.bound.cache_clear()
    details=[]
    for idx,t0 in enumerate(load('collapse/two')['rows']):
        i,j=t0['pair']
        x=t0['x']+1
        r=x-t0['t']-int(t0['kind']=='t_high')
        rem=[('field','acd'[k],r if a<0 else x-a) for k,a in t0['rem']]
        rev=('rev',i,x)
        options=[(rev,('fwd',j,r),*rem)]
        together=[a for a,(_,z) in enumerate(t0['rem']) if z==-1]
        if len(together)==2:options.append((rev,('force2',i+j,r)))
        for a in together:options.append((rev,('force1',j+rem[a][1],r),rem[1-a]))
        y,w,g=min((*l.bound(z),z) for z in options)
        old=F(pairs[idx]['drift'])
        details.append(dict(groups=g,weights=w,candidate=out(y),orbital=out(old)))
        pairs[idx]['drift']=out(min(old,y))
    base=load('balance/prices')
    for tag,d in base['labels'].items():
        i=tag[0]
        k=l.labels[i]
        pos=b.mm.K.index(k)
        p=int(tag[1])
        u=load('strong_score/early')[i]
        assert u['center']==d['center']
        d['radius']=u['rows'][p]['radius']
        a=l.number(D[i])
        J=l.number(M[str(k)]['0'])
        field=l.number(M[str(k)]['2'])
        bounds=load('orbit_new/prices')
        early=l.Q(3,[min(l.rt(a[m]*J[2*j-m]) for m in range(5) if 0<=2*j-m<=4)
                          for j in range(4)],p+1)
        generic=l.Q(3,[min(l.rt(field[m]*J[2*j-m]) for m in range(5) if 0<=2*j-m<=4)
                          for j in range(4)],p+1)
        base['common'][str(p)]=out(min(generic,F(base['common'][str(p)])))
        late=F(d['late'])
        for j in [2,3,4]:
            val=F(b.mm.weighted(pos,0,6-j,True))
            if j in (2,3):val=min(val,F(bounds[i+str(12-2*j)]['upper']))
            late=min(late,l.rt(l.Q(j,a,p+1)*val))
        d['early']=out(min(F(d['early']),early))
        d['late']=out(late)
    base.update(pairs=pairs,Dminus2=D,details=details)
    return base
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
