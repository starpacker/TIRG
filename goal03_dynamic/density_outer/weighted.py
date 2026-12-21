"""Independent centered-remainder prices on all precomputed selected-source metrics."""
from center import *
def run():
    stats=read('density_outer/signed')
    data=rows()
    out={}
    for j in (0,6,10,14,16):
        Y,u,l=linear(j)
        for n in (9,10,19):
            info=stats['new'+str(j)][str(n)]
            norm=sum(x[5]for x in data.values()if n==19 or x[1]==n)
            r=sum(F(info[z])for z in ('negative','high','inverse'))
            assert r>0 and norm>0
            b=sqrt(Y/(1/r+u/norm))+F(info['input'])
            out[f'{j},{n}']=dict(center_unweighted=up(Y),Cauchy_norm=up(norm),Ddual=up(r),price=up(b))
    return out
if __name__=='__main__':
    result=run()
    print(json.dumps(result,indent=1))
    if '--write'in sys.argv:
        with (here/'weighted.json').open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==read('density_outer/weighted')
