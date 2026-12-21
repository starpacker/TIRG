"""Outward recombination of the frozen low-OU static transfer, including both old guards."""
from projected import read,sqrt,up,F,prod,root,json,sys,ceil
from math import factorial,comb
from eighth import validate
def transfer(mag,adj=False):
    out=[F()]*9
    force=list(map(F,read('density_pre_exact/transfer')['force_squared']))
    for j,a in enumerate(mag):
        if not a:continue
        for i,u in enumerate(force):
            for b in range(min(i,j)+1):
                d=i+j-2*b
                out[d]+=a*sqrt(u)*comb(i,b)*comb(j,b)*factorial(b)*sqrt(F(factorial(d),factorial(i)*factorial(j)))
        if adj:out[j+1]+=2*sqrt((j+1)*F('47.974'))*a
    return out
def validate_counts():
    eps=F(1,2**52)
    low=[];high=[]
    for m in range(8):
        fixed=48*(3 if m>1 else 0)
        for b in range(min(3,m)+1):
            for s in range(4-b):
                if not 1<=m-b+s<=5:continue
                fixed+=48*comb(m,b)*3*123**max(s-1,0)*comb(5,s)
        extra=0
        if m>=6:
            for b in (2,3):
                if 1<=m-b+1<=5: extra+=48*comb(m,b)*5
        (high if m>=6 else low).append(fixed+extra)
    assert max(low)<3*10**7 and max(high)<200000
    # Include drift scalar preparation and all code branches.
    assert (3*10**7+500)*eps/(1-(3*10**7+500)*eps)<F('7e-9')
    den=[1487+4500*sum(t*t for t in k)for k in __import__('itertools').product(range(-3,4),repeat=3)if sum(t*t for t in k)<=9]
    k0=-F('.824')-F('.824')**3/6+sum((F('.18')*((d-1487)//4500)-F('.412'))*500/d for d in den)
    k1=F('1.974')-F('.824')**2/2-sum(F(250,d)for d in den)
    assert abs(k0)>F('.001') and abs(k1)>F('.00005')
    return low+high
def cost():
    low=read('density_ou_static/projected')
    tab=read('density_ou_static/eighth');validate(tab)
    power=[sqrt(sum(F(v['energy'][m])for v in tab.values()))for m in range(5)]
    gross=transfer([0]+power,True)
    control=transfer(list(map(F,low['grad'][1:])))
    # All coefficients b=0,1 have abs rounding <1e-12, including preparation.
    rel=F('4e-8')
    err=[rel*g for g in gross]
    energy=F(read('density_high/summary')['bands']['144']['energy'])
    neg=F(low['residual'])+sqrt(sum(err[m]**2/(m*F('2.974'))for m in range(1,6)))
    center=list(map(F,low['center']))
    fee=err[0]+sqrt(energy)*neg
    assert center[0]<=center[1]
    static=read('density_exact_end/bounded')
    cap=list(map(F,static['second']['caps']))
    orig=read('density_full_drift/enclosed')['high']
    src=read('density_mark_project/move5')
    before=read('density_full_drift/check')
    assert src['rows']==165966+2361188
    n=[];parts=[]
    for m,G in enumerate(src['gram'],6):
        assert cap[m-6]==F(orig[m-6])
        assert abs(G[0][0]-before[str(m)]['neg2'][-1])<F('1e-12')
        guard=F('.000239')if m==6 else F('.000138')
        assert sqrt(before[str(m)]['neg2'][-1])+guard-F('1e-18')>cap[m-6]
        assert G[0][1]==G[1][0]
        merge=sum(G[i][j]for i in range(2)for j in range(2))
        gram_err=F('2e-9')*(sqrt(G[0][0])+sqrt(G[1][1]))**2

        # Use a rational lower square root for the denominator.
        den=sqrt(m*F('2.974'))-F('1e-24')
        amt=(err[m]+rel*control[m])/den
        n.append(sqrt(merge+gram_err)+amt+guard)
        parts.append(dict(old=up(guard),rounding=up(amt),gram_square=up(gram_err),unprotected=up(sqrt(merge))))
    n8=sqrt(sum(F(a['order8'])for a in tab.values()))
    n.extend([cap[2]+n8,*cap[3:]])
    return dict(counts=validate_counts(),magnitudes=list(map(up,power)),envelope=list(map(up,gross)),
       control=list(map(up,control)),center_loss=up(-center[0]),fee=up(fee),
       rank8_increment=up(n8),six_seven=parts,negative=list(map(up,n)))
if __name__=='__main__':
    note=cost()
    print(json.dumps(note,indent=1))
    path=root/'checked.json'
    if '--write'in sys.argv:
        with path.open('x')as f:json.dump(note,f,indent=1);f.write('\n')
    assert note==json.loads(path.read_bytes())
