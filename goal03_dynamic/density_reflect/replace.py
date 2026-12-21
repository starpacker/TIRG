"""Joint high-rank bill with direct directional m=5 instead of a frequency-only bound."""
from channels import *
def compute(old):
    e,digest=data()
    e={k:v for k,v in e.items()if k[0]>=6}
    d=json.loads((here/'directed3-4-5.json').read_bytes(),parse_float=F)['5']
    t=Counter({i:F(v)for i,v in enumerate(['1.1815','.623','2.943','1.571','1.393'],6)})
    a=Counter({int(i):y for i,y in d['negative'].items()})
    high=Counter()
    for n in range(3,13):
        z=Channels(e,n)
        val=root(z.verify(z.trial()))
        high[n]=val
        print(n,ceil6(val),flush=True)
    def compact(x):return {str(i):ceil6(y)for i,y in x.items()}
    out=dict(energy_sha256=digest,only_high=compact(high),with_five=compact(a+high))
    for tag,x in [('five',a),('high',high),('marked',a+high),('joint',a+high+t),('five_with_old',a+t)]:
        out[tag]=dual.price(x,old[tag]['params']if old else None)
        print(tag,out[tag]['total'])
    return out
if __name__=='__main__':
    target=here/'replace.json'
    if '--store'in sys.argv:
        info=compute(None)
        with target.open('x',encoding='ascii')as f:json.dump(info,f,indent=1);f.write('\n')
    else:
        old=json.loads(target.read_bytes())
        info=compute(old)
        for tag,x in old.items():
            if 'total'in x:assert abs(F(x['total'])-F(info[tag]['total']))<F(1,10**6)
