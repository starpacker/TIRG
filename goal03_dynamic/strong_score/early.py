"""Same angular- and Wick-group charges as in early_ibp, with dissipative radii."""
from force import w,x,sys,here,F,json
sys.path.insert(0,str(here.parent/'early_ibp'))
import bound as b
assert b.dr is x
for k,row in w.load('burn_stein/transfer').items():
    r=int(k)
    b.mm.norms[r]=min(b.mm.norms[r],F(row['s'])**r)
    for j,t in row['steps'].items():
        b.mm.P[r][int(j)-1]=min(b.mm.P[r][int(j)-1],F(t['gradient']))
assert not b.mm.item.cache_info().currsize
def run():
    old=w.load('early_gauss/checked')
    data=w.load('strong_score/mark')
    mon=w.load('burn_stein/burn_prices')['moments']
    W=w.load('burn_stein/transfer')['6']['s']
    s=min(F(W),F(w.load('u_project/checked')['order']['6']['W0_root']))
    y6=b.up(F(15)/F('2.974')**3,F(1,6))+s
    result={}
    for idx,(label,k) in enumerate(zip('adc',b.mm.K)):
        key=str(k)
        raw=b.calc(idx)
        a=[sum(map(F,l)) for l in raw['coefficients']]
        oldg=old[label]
        a[-1]=sum(map(F,raw['coefficients'][-1][:-1]))+F(data[key]['transverse'])+sum(
                     F(v['upper'])/(1 if v['m'] else 2) for v in oldg['displacement'])
        rows=[]
        for p in range(1,5):
            lag=F(p,250)
            sl=next(t for t in b.load('grad_y_ext/slopes') if F(t['max_lag'])==lag)
            T=F(sl['J_slope'][key]['slope'])
            g=12*lag*T*y6**2*b.rt(b.Q(3,list(map(F,mon[key]['0'])),p))
            f=b.Q(3,a,p)
            assert b.out(f+g) and f+g<F(oldg['rows'][p-1]['radius'])
            rows.append(dict(gradient=b.out(g),force=b.out(f),radius=b.out(f+g)))
        result[label]=dict(powers=list(map(b.out,a)),center=oldg['force_center'],rows=rows)
    return result
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
