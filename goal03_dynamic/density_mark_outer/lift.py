from motion import *
from table import readkernel,setcost,Counter,comb
def lift(exe,K):
    import subprocess
    raw=[]
    for ln in subprocess.check_output([str(exe),str(K),'9']).splitlines():
        t,*v=ln.split()
        if t==b'u':
            Z={(0,0):float(v[0])}
            raw.append(Z)
        else:Z[int(v[0]),int(v[1])]=sqrt(float(v[2]))
    def charge(M,p):
        y=Counter({0:1.})
        for j in range(p//2):
            t=Counter()
            for k,P in y.items():
                for (r,l),v in M.items():
                    n=k+r-2*l
                    if l<=k and n<=4*(p//2-j-1):
                        t[n]+=P*comb(k,l)*comb(r,l)*factorial(l)*v
            y=t
        return y[0]**(1/p)
    return [{p:charge(t,p) for p in range(2,26,2)}for t in raw]
def source(exe,s):
    k=(0,0,1)if s=='a'else(0,1,1)
    K=sum(x*x for x in k)
    c=lift(exe.with_name('lift.exe'if os.name=='nt'else'lift'),K)
    b,d=readkernel(exe,K)
    for (n,j),v in b.items():
        if n<4:v.clear()
    hi=setcost(b,k)
    return [*c,hi]
def charge(s,amp,h0,h1,H):
    t=.004*tau
    p=lambda r:2*r/(r-2)
    def f(r):return circular(amp**2,p(r))*np.exp(rate(s,p(r))*t)
    def g(r):
        a=p(r)
        base=np.sqrt((83.974*np.arange(12)*(a-1)**np.maximum(np.arange(12)-1,0))@(amp*amp))*np.exp((80.994/a-1)*t)
        # Bismut weight r=3/2. The martingale is real for a real tangent,
        # so its L3 constant is that of a standard real normal.
        weight=(2**1.5/np.sqrt(np.pi))**(1/3)
        # Complex outputs: sum the squared real/imaginary gradient bounds.
        # Minkowski on the resulting global exponent a gives an extra sqrt(2)
        # unless one applies a joint L^2 -> L^(3/2) interpolation. The sharp
        # dimension-free constant follows instead from complex duality and
        # Minkowski on real and imaginary martingale components in L3.
        if a/1.5>1/(1-.68261479/2):
            cap=weight*circular(amp*amp,a)*np.exp(80.994*t/a)/np.sqrt(np.expm1(2*t))
            return np.minimum(base,cap)
        return base
    def take(row,v):
        return np.min([v(p)*x for p,x in row.items() if p>2],axis=0)
    a=sigma*take(h0,g)
    b=grad*take(h1,f)
    c=sigma*take(H,f)
    return np.stack([a,b,c])@weights*.004
if __name__=='__main__':
    if len(sys.argv)>1 and not sys.argv[1].startswith('--'):exe=Path(sys.argv[1])
    else:
        from table import system
        exe=system()
        system('lift',exe.parent)
    q=json.loads((here/'endpoint.json').read_bytes())
    data={}
    for s in 'ad':
        amp=np.array(q['terms'][s]['profile'])[:,1:31]
        x=source(exe,s)
        y=charge(s,amp,*x)
        print(s,[np.round(list(f.values()),2)for f in x],y,y.sum(),flush=True)
        data[s]=dict(moments=x,prices=y.tolist())
    if '--write'in sys.argv:
        with (here/'lift.json').open('x')as f:json.dump(data,f,indent=1);f.write('\n')
