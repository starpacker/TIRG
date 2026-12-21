"""Directed interval checks for B source units and all 3 x OU-rate grids."""
from pathlib import Path
import sys
dest=Path(__file__).resolve().parent
sys.path.insert(0,str(dest.parent/'density_tri_lag'))
import tri_source as upstream
sys.path.insert(0,str(dest))
from budget import *
sys.path.insert(0,str(dest.parent/'density_phase_lag_audit'))
import runpy
transition=runpy.run_path(str(dest.parent/'density_phase_lag_audit'/'check.py'))['transition']
def verify():
    assert F(sum(c.q[i] for i in target),500)==F('80.922')
    unit=1<<58;rate=1<<52
    ep=138*(F(554,unit)+F(5,rate))+F(1,unit)
    main=F(7704,unit)+F(50,rate)
    assert ep<F('4.19e-13') and main<F('3.79e-14')
    assert 2**127>max(25*unit**2,25*unit*1100*rate,25*unit*1100*34500*10**7*73)
    print('delta',float(ep),float(main))
    rows=json.loads((upstream.place/'exact.json').read_bytes())['terms']
    assert len(rows)==3
    for i,et in enumerate(['.115','.195','.92']):
        a,b=sorted((c.q[target[i]],c.rate(target)-c.q[target[i]]))
        ka=transition(a,b)
        ua=c.q[target[i]]+13
        ia=transition(ua,40500-ua)
        top=upstream.time(i)
        assert top[0]+top[1]==F('80.922')
        for j in [0,1]:
            y=F(et)*ka[j]/ia[1-j]
            z=rows[i]
            assert z['level']==10**15 and z['weight']==-round(y*z['level'])
            assert 0<top[3][0]<=y<=top[3][1]<1
        rates=set()
        for tag in ('F','G'):
            H=tri(i,tag)
            P=(upstream.modes[i],) if tag=='F' else upstream.modes[:i]+upstream.modes[i+1:]
            out=upstream.tr.marked(P,1)
            assert H=={c.enc(h):v for h,v in out.items()if v}
            assert all(0<abs(v)<5 for v in H.values())
            rates.update(c.rate(h) for h in H)
        for m in sorted(rates):
            p=transition(a,m);t=transition(b,m)
            x=upstream.tr.simplex(top[0],top[1],F(m,500))
            v=round(sum(500000*rate*x[j]/top[2][1-j] for j in [0,1])/2)
            assert 0<v<1100*rate
            for j in (0,1):
                z=(p[j]-t[1-j])*500/(b-a)
                assert x[0]<=z<=x[1]
                assert abs(v-500000*rate*z/ka[1-j])<1
        print(i,rows[i]['weight'],len(rates))
if __name__=='__main__':
    assert __debug__
    verify()
