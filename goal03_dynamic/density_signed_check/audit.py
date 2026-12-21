"""Enclose the streamed signed negative-norm squares with exact rational tails."""
from gamma_bound import *
from math import isfinite
def down(x,d=22):
    x=F(x)
    z=x*10**d//1
    a=str(abs(z)).zfill(d+1)
    return ('-'if z<0 else '')+a[:-d]+'.'+a[-d:]
def upperfmt(x):return down(F(ceil(F(x)*10**22),10**22))
def lowerroot(x):
    return F(isqrt(x.numerator*10**48//x.denominator),10**24)if x>0 else F()
def sqrt_range(a,b):return [down(lowerroot(a)),upper(sqrt(b))]
def band(level,n,h):
    d=json.loads((home/'sharp.json').read_bytes())
    b=d['bands'][str(h)][str(n)]
    g=d['scale']
    return F(sum(b['coeff'][:level+1]),g),sqrt(F(sum(b['coeff'][level+1:]),g))+sqrt(F(b['delta'],g))
def rs(n):return (7,8)if n==9 else (8,)
def budget(level,depth,n):
    assert 0<=level<=48 and 0<depth<1<<53
    val=[band(level,n,h)for h in rs(n)]
    signless=sum(sqrt(x)for x,d in val)**2
    return signless,F(depth,(1<<53)-depth)*signless,sum(d for x,d in val)
def cut_costs(level):
    d=json.loads((home/'energy.json').read_bytes())
    result={}
    for h in (7,8):
        c=d[str(h)]
        a=F(sum(c['energy'][level+1:]),c['scale'])
        b=F(c['all_rounding'],c['scale'])
        result[str(h)]=upper((sqrt(a)+sqrt(b))**2)
    for n in (9,10):result[str(n)]=upper(budget(level,1,n)[2])
    return result
def parse(x,level,f):
    assert x['f']==f and x['level']==level
    n7=sum(config('density_signed/selection7')['counts'][:level+1])
    n8=sum(config('density_signed/selection')['counts'][:level+1])
    assert x['m']==n7 and x['n']==n8
    cap=(comb(7,f)*(7-f)*n7 if f<7 else 0)+(comb(8,f)*(8-f)*n8 if f>3 else 0)
    ns=2**min(8,max(0,(cap//11500000).bit_length()))
    assert len(x['entries'])==len(x['values'])==ns
    rows=Counter()
    N=peak=active=0
    for nums,pair in zip(x['entries'],x['values']):
        assert len(nums)==18 and all(type(i)==int and i>=0 for i in nums)
        nf,m=nums[-2:]
        assert 0<=nf<=m<35000000 and (not m or nf)
        peak=max(peak,m);active=max(active,nf);N+=m
        assert len(pair)==2 and all(len(M)==4 and all(len(a)==4 for a in M)for M in pair)
        for j,(n,r,s)in enumerate(((10,3,3),(9,3,3),(9,3,2),(9,2,2))):
            for k in range(4):
                v,a=pair[0][j][k],pair[1][j][k]
                assert isfinite(v) and isfinite(a) and abs(v)<=a
                ops=nums[j*4+k]
                assert 0<=ops<=nf*3444**2
                if not ops:assert v==a==0
                if k!=f+r+s-n or k>s:assert not ops
                else:rows[n,r,s,k]+=F(v)
    assert N<=min(cap,10**10)
    return dict(shards=ns,entries=N,max_terms=peak,max_groups=active),rows
def inspect(folder,level,fs=range(3,8)):
    folder=Path(folder)
    stats={}
    rows=Counter()
    for f in fs:
        raw=(folder/f'shard{level}_{f}.json').read_bytes()
        stat,b=parse(json.loads(raw),level,f)
        assert not rows.keys()&b.keys()
        rows.update(b)
        stats[str(f)]=dict(sha256=hashlib.sha256(raw).hexdigest(),**stat)
    d=12500000+2*max(a['max_terms']for a in stats.values())+max(a['max_groups']for a in stats.values())
    return stats,rows,d
def bounds(folder,level):
    stats,rows,d=inspect(folder,level)
    assert len(rows)==14
    costs={}
    for n in (9,10):
        a,b,c=budget(level,d,n)
        g=sum(v*(1+(r!=s))for (t,r,s,k),v in rows.items()if t==n)
        assert g+b>=0
        lo=max(F(),lowerroot(g-b)-c)
        hi=sqrt(g+b)+c
        costs[n]=dict(binary_sum=g,absolute=a,square_error=b,omitted=c,lower=lo,upper=hi)
    return stats,rows,d,costs
def check(folder,level):
    stats,rows,d,out=bounds(folder,level)
    result={}
    for n,O in out.items():
        result[str(n)]=dict(square=str(O['binary_sum']),signless=upper(O['absolute']),
            square_error=upper(O['square_error']),tail_norm=upper(O['omitted']),
            norm=[down(O['lower']),upper(O['upper'])])
    lo=sum(t['lower']**2 for t in out.values())
    hi=sum(t['upper']**2 for t in out.values())
    return dict(level=level,receipts=stats,depth=d,gamma=upper(F(d,(1<<53)-d)),
         components={'_'.join(map(str,k)):str(v)for k,v in sorted(rows.items())},
         bounds=result,joint=sqrt_range(lo,hi))
def summary():
    C,T=constants()
    return dict(coefficients=T,levels={str(j):cut_costs(j)for j in (4,14,16,18,20,22,24,48)},
         conservative=prices(F(341),F(1116),C,10012500000))
if __name__=='__main__':
    if '--level'in sys.argv:
        level=int(sys.argv[sys.argv.index('--level')+1])
        source=Path(sys.argv[sys.argv.index('--dir')+1])if '--dir'in sys.argv else home.parent/'density_signed'
        result=check(source,level)
        name=f'bound{level}'
        print(result['bounds'],result['joint'])
    else:
        result=summary()
        name='summary'
        print(result['levels'])
    p=home/(name+'.json')
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    elif p.exists():assert result==json.loads(p.read_bytes())
