"""Shell-resolved price of the omitted source and the signless transfer."""
from energy import *
from functools import cache
grid=10**44
agrid=10**32
@cache
def kernels(x,r):
    sums=Counter()
    for A,z in terms(x,r):
        d=factorial(r)//multi(A)
        assert z%d==0
        t=sum(q[i]for i in A)
        sums[t]+=F((z*z//d)*500**(r+1)*factorial(r),U**2*prod(q[i]for i in A))
    return sums
@cache
def price_leg(shell,r,total):
    upper=[]
    for i,v in enumerate(V):
        if tuple(sorted(map(abs,v)))!=v or mag(v)!=shell:continue
        x=q[i]
        assert x<total
        upper.append(sum(ceil(a*agrid/(total-x+t))for t,a in kernels(i,r).items()))
    assert len(upper)==1+(shell==9)
    return max(upper)
def factor(H,n):
    r=n+1-len(H)
    T=[1487+4500*i for i in H]
    s=sum(T)
    v=comb(n,r)*sum(x*price_leg(i,r,s)for x,i in zip(T,H))
    return (v+s-1)//s
def weighted(api,w,h):
    ref=config('density_signed/selection'+('7'if h==7 else ''))
    path=w/f'signed{h}'
    assert digest(path)==ref['sha256']
    ptr=ct.c_void_p()
    api.energy.argtypes=[ct.c_char_p,ct.c_int,ct.c_void_p,ct.c_void_p]
    rc=api.energy(os.fsencode(path),h,bytes(shells.index(mag(u))for u in V),ct.byref(ptr))
    assert rc==0,rc
    result={str(n):dict(coeff=[0]*49,delta=0)for n in range(9,h+3)}
    prior=[0]*49;mass=0;count=[0]*49
    for P in combinations_with_replacement(range(9),h):
        t=sum(comb(x+i,i+1)for i,x in enumerate(P))
        labels=[shells[j]for j in P]
        rates=[1487+4500*i for i in labels]
        p=500**(h-1)*sum(rates)*10**8
        d=48*prod(rates)
        prices=None
        for j in range(49):
            u=ptr.value+128*(j*12870+t)
            c=ct.c_uint64.from_address(u).value
            if not c:continue
            if prices is None:prices={k:factor(labels,int(k))for k in result}
            count[j]+=c
            buf=ct.string_at(u,128)
            m=int.from_bytes(buf[8:16],'little')
            b=sum(int.from_bytes(buf[16*i+16:16*i+32],'little')<<(32*i)for i in range(5))
            v=(p*b+d-1)//d
            e=(9*p*m+d-1)//d
            prior[j]+=v;mass+=e
            for k,s in prices.items():
                result[k]['coeff'][j]+=(v*s+agrid-1)//agrid
                result[k]['delta']+=(e*s+agrid-1)//agrid
    source=json.loads((home/'energy.json').read_bytes())[str(h)]
    assert prior==source['energy'] and mass==source['all_rounding']and count==ref['counts']
    return result
def report(w):
    z=run(w,weighted)
    val=lambda h,n:z[str(h)][str(n)]
    summary={}
    for h,n in [(7,9),(8,9),(8,10)]:
        t=val(h,n)
        print(h,n,upper(F(sum(t['coeff']),grid)))
    for j in (4,14,16,18,20,22,24,48):
        def norm(h,n):
            t=val(h,n)
            return sqrt(F(sum(t['coeff'][j+1:]),grid))+sqrt(F(t['delta'],grid))
        u,v=upper(norm(7,9)+norm(8,9)),upper(norm(8,10))
        summary[str(j)]=[u,v]
        print(j,u,v)
    return dict(scale=grid,bands=z,tail_norms=summary)
if __name__=='__main__':
    result=report(Path(sys.argv[1]))
    p=home/'sharp.json'
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==json.loads(p.read_bytes())
